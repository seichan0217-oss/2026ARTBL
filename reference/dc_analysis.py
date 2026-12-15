#!/usr/bin/env python3
"""Drift chamber (DC) の解析: drift time 分布、ヒット数、効率、位置。

DC の割り当て（ログノート「Drift chamberの解析」タブ）:
  上流 水平 (UX) rayraw1 ch25  v = 0.04481 mm/ns
  上流 鉛直 (UY) rayraw1 ch13  v = 0.04450 mm/ns
  下流 水平 (DX) rayraw2 ch25  v = 0.04467 mm/ns
  下流 鉛直 (DY) rayraw2 ch13  v = 0.04380 mm/ns
  中心位置 0 mm、有効領域 80 mm。T0 は分からないので、finger のヒットが x=0, y=0 になるように決める。

finger scintillator は AmQ の Str-LRTDC (.11) の ch0 と ch1 を使う（--finger-ch で変更）。
ログノートの対応表は「ch1: finger1, ch2: finger2」だが、run1180 以降は LR ch2 がトリガー
（RAYRAW のイベントと 100% 一致、HR ch19 と同じ数）になっていて、トリガーと 100% 一致して
イベントの数 % だけに出るのは ch0 と ch1 だったため。

時刻の向き: RAYRAW の TDC の値は時間が経つほど小さくなる（common stop 的）。DC の分布は
~6400 カウントに鋭い端（drift time = 0 側）があり、そこから値の小さい側へ伸びる。1 イベントに
複数の leading があるときは、一番早いヒット = 値が一番大きいヒットを drift time に使う。
位置は x = v * 0.625 ns * (T0 - tdc) [mm]（T0 = finger イベントの tdc のピーク）。
x の正の向きは「drift time が長い向き」で、実験室の X/Y の向きとの対応は未確認。
1 カウント = 0.625 ns は plot_rayraw_tdc.py と同じ仮定で、未確認。

使い方:
  python3 dc_analysis.py 1187                 # 1 run
  python3 dc_analysis.py 1187 1188            # 複数 run（run ごとの図 + run 依存の図）

入力: $ANA_ROOT_DIR/run%06d.root（AmQ, decode）と rayraw{1,2}_run%06d.root（decode_rayraw）。
      無ければ生データから作る。
出力: 図   $ANA_PLOT_DIR/dc/run%06d_dc_*.png、dc_summary_*.png
      表   $ANA_PLOT_DIR/dc/dc_summary.tsv
      ROOT $ANA_OUT_DIR/dc/dc_run%06d.root（イベントごとの DC の量、tree "dc"）
"""
import os
import ana_paths as P  # paths from ../config.sh
import argparse, os, subprocess, sys
import numpy as np
import awkward as ak
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = P.RAW_DIR
ROOT_DIR = P.ROOT_DIR
OUT_ROOT_DIR = os.path.join(P.OUT_DIR, "dc")
PLOT_DIR = P.plot_dir("dc")
DEC_RAYRAW = P.DEC_RAYRAW
DEC_AMQ = P.DEC_AMQ

NS_PER_COUNT = 0.625          # 仮定（未確認）
FRAME_NS = 524288
STAMP_NS = 1024
TDC_DEPTH = 16                # 1 ch に記録される leading の最大数（これに達したら最初のヒットを失っている可能性）

# name, board, ch, drift velocity [mm/ns], label
PLANES = [("UX", 1, 25, 0.04481, "upstream horizontal (rayraw1 ch25)"),
          ("UY", 1, 13, 0.04450, "upstream vertical (rayraw1 ch13)"),
          ("DX", 2, 25, 0.04467, "downstream horizontal (rayraw2 ch25)"),
          ("DY", 2, 13, 0.04380, "downstream vertical (rayraw2 ch13)")]
COLORS = {"UX": "#1f77b4", "UY": "#ff7f0e", "DX": "#2ca02c", "DY": "#d62728"}


def ensure(path, dat, decoder):
    if os.path.exists(path):
        return path
    if not os.path.exists(dat):
        raise FileNotFoundError(f"{path} も {dat} もありません")
    print(f"  decoding {dat} -> {path}")
    subprocess.run([decoder, dat, path], stdout=subprocess.DEVNULL)
    if not os.path.exists(path):
        raise RuntimeError(f"decode failed: {dat}")
    return path


def load_rayraw(board, run):
    p = ensure(f"{ROOT_DIR}/rayraw{board}_run{run:06d}.root",
               f"{DATA_DIR}/rayraw{board}_run{run:06d}.dat", DEC_RAYRAW)
    return uproot.open(p)["tree"].arrays(["event_number", "overflow", "has_stamp", "stamp_hbf",
                                          "stamp_count", "tdc_lead_ch", "tdc_lead"])


def rayraw_time(r, base_frame):
    """RAYRAW のイベント時刻 [ns]（AmQ の最初の frame から）。match_rayraw_hits.py と同じ方法。"""
    has = ak.to_numpy(r.has_stamp).astype(bool)
    hbf = ak.to_numpy(r.stamp_hbf).astype(np.int64)
    cnt = ak.to_numpy(r.stamp_count).astype(np.int64)
    t = np.full(len(has), np.nan)
    h = hbf[has]
    wraps = np.concatenate(([0], np.cumsum(h[1:] + 0x4000 < h[:-1])))
    frame = wraps * 0x8000 + h
    frame += int(np.floor((base_frame - frame[0]) / 32768 + 0.5)) * 32768
    t[has] = (frame - base_frame) * FRAME_NS + cnt[has] * STAMP_NS
    return t


WRAP_NS = 0x8000 * FRAME_NS  # RAYRAW の stamp_hbf（15 bit）が一周する時間 = 約 17.18 s


def align_wrap(t_ray, t_ref, kmax=3, nsample=3000, win=2 * STAMP_NS):
    """rayraw_time は最初のイベントを AmQ の最初の frame に一番近い周回に置くので、
    AmQ がトリガーより 8.6 s 以上前から記録を始めた run では 1 周（17.18 s）ずれる。
    参照ヒット（トリガー）と一番よく一致する周回 k を探し、k × WRAP_NS だけずらす。"""
    t_ref = np.sort(t_ref[np.isfinite(t_ref)])
    ok = np.flatnonzero(np.isfinite(t_ray))
    if len(t_ref) == 0 or len(ok) == 0:
        return t_ray
    s = t_ray[ok[np.linspace(0, len(ok) - 1, min(nsample, len(ok))).astype(int)]]
    best_k, best_n = 0, -1
    for k in range(-kmax, kmax + 1):
        x = s + k * WRAP_NS
        i = np.clip(np.searchsorted(t_ref, x), 1, len(t_ref) - 1)
        d = np.minimum(np.abs(t_ref[i] - x), np.abs(t_ref[i - 1] - x))
        n = int((d < win).sum())
        if n > best_n:
            best_k, best_n = k, n
    if best_k != 0:
        print(f"  align_wrap: RAYRAW の時刻を {best_k:+d} 周（{best_k * WRAP_NS * 1e-9:+.2f} s）ずらした")
    return t_ray + best_k * WRAP_NS


def match_hits(t_hit, t_ray, search=20000.0, margin=16.0):
    """各 RAYRAW イベントに、AmQ のヒットが時間窓の中にあるか（窓は自動で探す）。"""
    t_hit = np.sort(t_hit)
    n = len(t_hit)
    ok = np.isfinite(t_ray)
    out = np.zeros(len(t_ray), bool)
    if n == 0:
        return out, np.nan
    tr = t_ray[ok]
    i = np.searchsorted(t_hit, tr)
    dp = t_hit[np.clip(i - 1, 0, n - 1)] - tr
    dn = t_hit[np.clip(i, 0, n - 1)] - tr
    d = np.where(np.abs(dp) < np.abs(dn), dp, dn)
    near = np.sort(d[np.abs(d) <= search])
    if len(near) == 0:
        return out, np.nan
    width = STAMP_NS + 2 * margin
    c = np.searchsorted(near, near + width, side="right") - np.arange(len(near))
    lo = near[np.argmax(c)] - margin
    out[ok] = np.searchsorted(t_hit, tr + lo) < np.searchsorted(t_hit, tr + lo + width, side="right")
    return out, lo


def load_amq_flags(run, t_ray_fn, finger_chs, trig_ch):
    p = ensure(f"{ROOT_DIR}/run{run:06d}.root", f"{DATA_DIR}/run{run:06d}.dat", DEC_AMQ)
    f = uproot.open(p)
    d2 = f["tree2"].arrays(["tf_id", "hbf_id"], library="np")
    base = int((d2["tf_id"].astype(np.int64) + d2["hbf_id"]).min())
    h = f["tree"].arrays(["ip", "ch", "tdc", "tf_id", "hbf_id", "data_type"])
    ip3 = ak.to_numpy(h.ip[:, 3])
    sel = (ip3 == 11) & (ak.to_numpy(h.data_type) == 0)
    ch = ak.to_numpy(h.ch[sel])
    t = ((ak.to_numpy(h.tf_id[sel]).astype(np.int64) + ak.to_numpy(h.hbf_id[sel]) - base) * FRAME_NS
         + ak.to_numpy(h.tdc[sel]).astype(np.int64))
    t_ray = align_wrap(t_ray_fn(base), t[ch == trig_ch].astype(float))
    flags, info = {}, {}
    for c in list(finger_chs) + [trig_ch]:
        flags[c], lo = match_hits(t[ch == c].astype(float), t_ray)
        info[c] = dict(n_hit=int((ch == c).sum()), lo=lo)
    return flags, info


def first_hits(r, ch, tmin, tmax):
    """ch の leading のうち [tmin, tmax] にあるもの: 一番大きい値（= 一番早いヒット）と数。"""
    v_all = r.tdc_lead[r.tdc_lead_ch == ch]
    n_raw = ak.to_numpy(ak.num(v_all))
    v = v_all[(v_all >= tmin) & (v_all <= tmax)]
    n = ak.to_numpy(ak.num(v))
    first = ak.to_numpy(ak.fill_none(ak.max(v, axis=1), -1)).astype(float)
    first[n == 0] = np.nan
    return first, n, n_raw


def peak(x, lo, hi, binw=10.0):
    """[lo, hi] の中のピーク位置と幅（最頻値から ±2σ で切り詰めた平均と標準偏差を反復）。"""
    x = x[np.isfinite(x) & (x >= lo) & (x <= hi)]
    if len(x) < 20:
        return np.nan, np.nan, len(x)
    h, e = np.histogram(x, np.arange(lo, hi + binw, binw))
    m, s = e[np.argmax(h)] + binw / 2, 100.0
    for _ in range(20):
        y = x[np.abs(x - m) < max(2 * s, 2 * binw)]
        if len(y) < 10:
            break
        m2, s2 = y.mean(), y.std()
        if abs(m2 - m) < 0.01 and abs(s2 - s) < 0.01:
            break
        m, s = m2, s2
    # 2σ で切った正規分布の std は 0.88σ
    return m, s / 0.880, len(y)


def noise_level(r, ch, lo=7000, hi=12000):
    """ドリフト窓の外 (tdc in [lo, hi]) の leading の数から、1 カウントあたりの偶然ヒット率 / event。"""
    v = ak.to_numpy(ak.flatten(r.tdc_lead[r.tdc_lead_ch == ch]))
    return ((v >= lo) & (v <= hi)).sum() / (hi - lo) / len(r)


def analyze(run, args):
    print(f"== run {run}")
    r1, r2 = load_rayraw(1, run), load_rayraw(2, run)
    if len(r1) != len(r2) or not np.array_equal(ak.to_numpy(r1.event_number), ak.to_numpy(r2.event_number)):
        print(f"  WARNING: rayraw1 ({len(r1)}) と rayraw2 ({len(r2)}) のイベントが揃っていない。skip")
        return None
    boards = {1: r1, 2: r2}
    nev = len(r1)
    flags, finfo = load_amq_flags(run, lambda base: rayraw_time(r1, base), args.finger_ch, args.trig_ch)
    fa, fb = flags[args.finger_ch[0]], flags[args.finger_ch[1]]
    fboth = fa & fb
    trig = flags[args.trig_ch]
    print(f"  events {nev}, trigger(LR ch{args.trig_ch}) matched {trig.mean()*100:.2f}%, "
          f"finger ch{args.finger_ch[0]} {fa.sum()}, ch{args.finger_ch[1]} {fb.sum()}, both {fboth.sum()}")

    res = dict(run=run, nev=nev, trig_match=trig.mean(), n_fa=int(fa.sum()), n_fb=int(fb.sum()),
               n_fboth=int(fboth.sum()),
               ov1=float(ak.to_numpy(r1.overflow).mean()), ov2=float(ak.to_numpy(r2.overflow).mean()))
    ev = {"finger_a": fa, "finger_b": fb, "trig_match": trig,
          "overflow1": ak.to_numpy(r1.overflow), "overflow2": ak.to_numpy(r2.overflow)}
    pl = {}
    for name, b, ch, v, label in PLANES:
        first, n, n_raw = first_hits(boards[b], ch, args.tmin, args.tmax)
        t0, sig, npk = peak(first[fboth], args.tmin, args.tmax) if fboth.sum() else (np.nan, np.nan, 0)
        x = v * NS_PER_COUNT * (t0 - first)
        noise = noise_level(boards[b], ch)
        acc = 1 - np.exp(-noise * (args.tmax - args.tmin))      # 窓の中に偶然ヒットが入る確率
        eff_f = (n[fboth] > 0).mean() if fboth.sum() else np.nan
        eff_f_err = np.sqrt(eff_f * (1 - eff_f) / fboth.sum()) if fboth.sum() else np.nan
        # finger イベントで、T0 ± win の狭い窓にヒットがある割合（偶然ヒットの寄与が小さい）
        win = args.narrow
        near = np.abs(first - t0) <= win
        eff_n = near[fboth].mean() if fboth.sum() else np.nan
        sat = (n_raw >= TDC_DEPTH)
        pl[name] = dict(first=first, n=n, n_raw=n_raw, x=x, t0=t0, sig=sig, v=v, label=label)
        res.update({f"{name}_eff_all": float((n > 0).mean()), f"{name}_eff_finger": float(eff_f),
                    f"{name}_eff_finger_err": float(eff_f_err), f"{name}_eff_narrow": float(eff_n),
                    f"{name}_acc": float(acc), f"{name}_t0": float(t0), f"{name}_sig": float(sig),
                    f"{name}_sig_mm": float(sig * NS_PER_COUNT * v), f"{name}_mult": float(n[n > 0].mean()) if (n > 0).any() else np.nan,
                    f"{name}_sat": float(sat.mean())})
        ev.update({f"{name}_tdc": first, f"{name}_nhit": n.astype(np.int32), f"{name}_nraw": n_raw.astype(np.int32),
                   f"{name}_x": x})
        print(f"  {name}: eff(all) {(n>0).mean()*100:5.1f}%  eff(finger) {eff_f*100:5.1f}±{eff_f_err*100:.1f}%  "
              f"eff(finger, T0±{win}) {eff_n*100:5.1f}%  accidental {acc*100:4.1f}%  "
              f"T0 {t0:7.1f}  sigma {sig:5.1f} cnt = {sig*NS_PER_COUNT*v:4.2f} mm  sat(>= {TDC_DEPTH} hits) {sat.mean()*100:.1f}%")

    os.makedirs(OUT_ROOT_DIR, exist_ok=True)
    with uproot.recreate(f"{OUT_ROOT_DIR}/dc_run{run:06d}.root") as fo:
        fo["dc"] = {k: (np.nan_to_num(a, nan=-9999.0) if a.dtype.kind == "f" else a.astype(np.int32))
                    for k, a in ev.items()}
    plot_run(run, boards, pl, fboth, fa, fb, res, args)
    return res


def ns_axis(ax):
    s = ax.secondary_xaxis("top", functions=(lambda c: c * NS_PER_COUNT, lambda t: t / NS_PER_COUNT))
    s.set_xlabel("[ns] (x0.625, assumed)", fontsize=7)
    s.tick_params(labelsize=7)


def plot_run(run, boards, pl, fboth, fa, fb, res, args):
    os.makedirs(PLOT_DIR, exist_ok=True)
    tag = f"run{run:06d}"
    nf = int(fboth.sum())

    # 1) drift time (first hit) と位置
    fig, axs = plt.subplots(2, 4, figsize=(20, 8.5))
    bins = np.arange(0, 7200, 40)
    for j, (name, *_rest) in enumerate(PLANES):
        p = pl[name]
        ax = axs[0, j]
        for lab, m, st in (("all events", slice(None), "-"), (f"finger ch{args.finger_ch[0]}&ch{args.finger_ch[1]}", fboth, "-")):
            x = p["first"][m]
            h, _ = np.histogram(x[np.isfinite(x)], bins)
            ax.step(bins[:-1], h / max(h.max(), 1), where="post", label=f"{lab} (N={np.isfinite(x).sum()})")
        ax.axvline(p["t0"], color="k", ls=":", lw=1, label=f"T0 = {p['t0']:.0f}")
        ax.set_xlabel("first-hit TDC [count]  (larger = earlier)")
        ax.set_ylabel("normalized")
        ax.set_title(f"{name}: {p['label']}", fontsize=10)
        ax.legend(fontsize=8)
        ns_axis(ax)
        ax = axs[1, j]
        xb = np.arange(-60, 120, 1.0)
        for lab, m in (("all events", slice(None)), ("finger both", fboth)):
            x = p["x"][m]
            h, _ = np.histogram(x[np.isfinite(x)], xb)
            ax.step(xb[:-1], h / max(h.max(), 1), where="post", label=lab)
        ax.axvspan(-40, 40, color="0.9", zorder=0, label="+-40 mm")
        ax.set_xlabel(f"position = v*(T0 - t) [mm]  (v = {p['v']} mm/ns)")
        ax.set_title(f"finger peak sigma = {p['sig']*NS_PER_COUNT*p['v']:.2f} mm ({p['sig']*NS_PER_COUNT:.0f} ns)", fontsize=9)
        ax.legend(fontsize=8)
    fig.suptitle(f"DC drift time / position, run {run}  (events {res['nev']}, finger both {nf})")
    fig.tight_layout()
    fig.savefig(f"{PLOT_DIR}/{tag}_dc_drift.png", dpi=90)
    plt.close(fig)

    # 2) ヒット数と効率
    fig, axs = plt.subplots(1, 3, figsize=(18, 5))
    ax = axs[0]
    mb = np.arange(0, TDC_DEPTH + 2) - 0.5
    for name, *_ in PLANES:
        h, _ = np.histogram(pl[name]["n"][fboth], mb)
        ax.step(mb[:-1] + 0.5, h / max(h.sum(), 1), where="mid", color=COLORS[name], label=name)
    ax.set_yscale("log"); ax.set_xlabel(f"leading hits in [{args.tmin}, {args.tmax}] / event (finger both)")
    ax.set_ylabel("fraction"); ax.legend(); ax.set_title("hit multiplicity")
    ax = axs[1]
    names = [p[0] for p in PLANES]
    xs = np.arange(len(names))
    for k, (key, lab) in enumerate((("eff_all", "all events"), ("eff_finger", "finger both"),
                                     ("eff_narrow", f"finger both, |t-T0|<={args.narrow}"), ("acc", "accidental (est.)"))):
        vals = [res[f"{n}_{key}"] * 100 for n in names]
        ax.bar(xs + (k - 1.5) * 0.2, vals, 0.2, label=lab)
        for xx, vv in zip(xs + (k - 1.5) * 0.2, vals):
            ax.text(xx, vv + 1, f"{vv:.0f}", ha="center", fontsize=7)
    ax.set_xticks(xs, names); ax.set_ylim(0, 110); ax.set_ylabel("events with a hit [%]")
    ax.legend(fontsize=8); ax.set_title("efficiency")
    ax = axs[2]
    for b, r in boards.items():
        ch = ak.to_numpy(ak.flatten(r.tdc_lead_ch))
        v = ak.to_numpy(ak.flatten(r.tdc_lead))
        inwin = (v >= args.tmin) & (v <= args.tmax)
        h = np.bincount(ch[inwin], minlength=32)[:32] / len(r)
        ax.bar(np.arange(32) + (b - 1.5) * 0.4, h, 0.4, label=f"rayraw{b}")
    ax.set_xlabel("RAYRAW TDC ch"); ax.set_ylabel(f"leading hits in [{args.tmin}, {args.tmax}] / event")
    ax.set_title("occupancy, all channels (DC planes = ch13, ch25)"); ax.legend()
    fig.suptitle(f"DC hits, run {run}")
    fig.tight_layout()
    fig.savefig(f"{PLOT_DIR}/{tag}_dc_hits.png", dpi=90)
    plt.close(fig)

    # 3) 位置の相関（上流 vs 下流、x vs y）
    fig, axs = plt.subplots(1, 4, figsize=(20, 4.8))
    rng = [[-60, 100], [-60, 100]]
    for ax, (a, b) in zip(axs, (("UX", "DX"), ("UY", "DY"), ("UX", "UY"), ("DX", "DY"))):
        xa, xb_ = pl[a]["x"], pl[b]["x"]
        ok = np.isfinite(xa) & np.isfinite(xb_)
        ax.hist2d(xa[ok], xb_[ok], bins=80, range=rng, cmap="viridis", norm=matplotlib.colors.LogNorm())
        okf = ok & fboth
        ax.plot(xa[okf], xb_[okf], ",", color="r", alpha=0.5)
        ax.set_xlabel(f"{a} [mm]"); ax.set_ylabel(f"{b} [mm]")
        ax.set_title(f"{b} vs {a}  (red: finger both)", fontsize=10)
        ax.set_aspect("equal")
    fig.suptitle(f"DC position correlations, run {run}")
    fig.tight_layout()
    fig.savefig(f"{PLOT_DIR}/{tag}_dc_corr.png", dpi=90)
    plt.close(fig)


def plot_summary(rows, args):
    import csv
    rows = [r for r in rows if r]
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(f"{PLOT_DIR}/dc_summary.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, keys, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
    runs = np.array([r["run"] for r in rows])
    fig, axs = plt.subplots(2, 2, figsize=(16, 9), sharex=True)
    for name, *_ in PLANES:
        c = COLORS[name]
        g = lambda k: np.array([r[f"{name}_{k}"] for r in rows])
        axs[0, 0].errorbar(runs, g("eff_finger") * 100, g("eff_finger_err") * 100, fmt="o-", color=c, label=f"{name} finger both")
        axs[0, 0].plot(runs, g("eff_narrow") * 100, "s--", color=c, mfc="none", label=f"{name} |t-T0|<={args.narrow}")
        axs[0, 1].plot(runs, g("t0"), "o-", color=c, label=name)
        axs[1, 0].plot(runs, g("sig_mm"), "o-", color=c, label=name)
        axs[1, 1].plot(runs, g("acc") * 100, "o-", color=c, label=f"{name} accidental")
        axs[1, 1].plot(runs, g("eff_all") * 100, "^:", color=c, label=f"{name} all events")
    axs[0, 0].set_ylabel("efficiency [%]"); axs[0, 0].set_ylim(0, 105); axs[0, 0].legend(fontsize=7, ncol=2)
    axs[0, 1].set_ylabel("T0 = finger peak [TDC count]"); axs[0, 1].legend(fontsize=8)
    axs[1, 0].set_ylabel("finger peak sigma [mm]"); axs[1, 0].legend(fontsize=8); axs[1, 0].set_ylim(0, None)
    axs[1, 1].set_ylabel("[%]"); axs[1, 1].legend(fontsize=7, ncol=2); axs[1, 1].set_ylim(0, 105)
    nf = np.array([r["n_fboth"] for r in rows])
    for ax in axs[1]:
        ax.set_xlabel("run")
    ax2 = axs[0, 1].twinx()
    ax2.bar(runs, nf, color="0.85", zorder=0, width=0.6)
    ax2.set_ylabel("finger-both events", color="0.5")
    axs[0, 1].set_zorder(ax2.get_zorder() + 1); axs[0, 1].patch.set_visible(False)
    fig.suptitle("DC summary vs run")
    fig.tight_layout()
    fig.savefig(f"{PLOT_DIR}/dc_summary_vs_run.png", dpi=90)
    plt.close(fig)
    print(f"summary: {PLOT_DIR}/dc_summary.tsv, dc_summary_vs_run.png")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("runs", type=int, nargs="+")
    p.add_argument("--finger-ch", type=int, nargs=2, default=[0, 1], help="finger の LR-TDC (.11) ch（既定 0 1）")
    p.add_argument("--trig-ch", type=int, default=2, help="トリガーの LR-TDC ch（確認用、既定 2）")
    p.add_argument("--tmin", type=int, default=1000, help="drift 窓の下限 [count]（既定 1000）")
    p.add_argument("--tmax", type=int, default=6800, help="drift 窓の上限 [count]（既定 6800）")
    p.add_argument("--narrow", type=int, default=600, help="finger イベントの狭い窓 |t-T0| [count]（既定 600）")
    args = p.parse_args()
    rows = []
    for run in args.runs:
        try:
            rows.append(analyze(run, args))
        except Exception as e:  # 1 run の失敗で全体を止めない
            print(f"  ERROR run {run}: {e}")
    if len(args.runs) > 1:
        plot_summary(rows, args)


if __name__ == "__main__":
    main()
