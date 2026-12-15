#!/usr/bin/env python3
"""上流 jet chamber（rayraw1）の解析: ワイヤーごとの drift time、効率、位置、分解能、ビームの広がり。

ログノート「Drift chamberの解析」タブ:
  上流 水平 (X): rayraw1 ch25, v = 0.04481 mm/ns / 上流 鉛直 (Y): rayraw1 ch13, v = 0.04450 mm/ns
  中心位置 0 mm、有効領域 80 mm。T0 は finger のヒットが x=0, y=0 になるように決める。
  Z はビーム軸で下流が正、Y は天頂、X はフェンス方向。

既定ではログノートのとおり X = ch25、Y = ch13 の 1 本ずつだけを使う（--x-wires / --y-wires で変更）。
ほかのワイヤーも使う場合の候補（run1187 のヒット時刻の相関から決めた。ログノートには書かれていない）:
  X: ch21, 22, 25, 26, 29（+ ch30）   Y: ch10, 13, 14, 17, 18（+ ch9）
  同じグループのワイヤーは first-hit の時刻の相関係数が 0.73〜0.99、グループ間は 0.15〜0.32。
  ch9 と ch30 は効率が低く（finger イベントで 12〜24%）、finger のピーク位置もずれる。
  同じ drift velocity を、そのグループの全ワイヤーに使う。
  ワイヤーが 2 本以上あるときだけ、残差（分解能）と「ほかのワイヤーで測った位置ごとの効率」を出す。

TDC: 1 カウント = 0.625 ns（RAYRAW1 の TDC 窓 0〜800 x 10 ns = 8 µs が約 12800 カウントで切れることで確認）。
値は時間が経つほど小さくなるので、各ワイヤーで窓の中の一番大きい値（一番早いヒット）を使う。
位置: x_i = v * 0.625 ns * (T0_i - tdc_i)（T0_i = そのワイヤーの finger イベントのピーク）。
イベントの位置は、ヒットのあるワイヤー（--min-wires 本以上）の平均。
分解能: 各ワイヤーの x_i と、ほかのワイヤーの平均との差（残差）の幅から求める（トラックはほぼ z に平行と仮定）。
finger は AmQ の LR-TDC (.11) ch0 と ch1（dc_analysis.py と同じ。--finger-ch で変更）。

使い方:
  python3 jc_upstream.py 1187                                          # ch25 と ch13 だけ
  python3 jc_upstream.py 1187 --x-wires 21 22 25 26 29 --y-wires 10 13 14 17 18
出力: $ANA_PLOT_DIR/jc/run%06d_jcu_x<ch>_y<ch>_*.png、数値は標準出力
"""
import os
import ana_paths as P  # paths from ../config.sh
import argparse, os, sys
import numpy as np
import awkward as ak
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_analysis import load_rayraw, load_amq_flags, rayraw_time, peak  # noqa: E402

NS = 0.625
PLOT_DIR = P.plot_dir("jc")
V_DRIFT = {"X": 0.04481, "Y": 0.04450}
LABEL = {"X": "horizontal (doc: ch25)", "Y": "vertical (doc: ch13)"}
HALF = 40.0   # 有効領域 80 mm


def first_hit(r, ch, tmin, tmax):
    v = r.tdc_lead[(r.tdc_lead_ch == ch) & (r.tdc_lead >= tmin) & (r.tdc_lead <= tmax)]
    f = ak.to_numpy(ak.fill_none(ak.max(v, axis=1), -1)).astype(float)
    f[f < 0] = np.nan
    return f


def edges(x, binw=0.5):
    """near: drift 距離 0（ワイヤーの面）= 負の側から見て、分布が最大値の 2% を初めて超える位置。far: 99% 点。"""
    x = x[np.isfinite(x)]
    e = np.arange(-60, 60 + binw, binw)
    h, _ = np.histogram(x, e)
    near = e[np.argmax(h >= 0.02 * h.max())]
    return dict(near=near, far=np.percentile(x, 99), p01=np.percentile(x, 1))


def eff_vs_x(W, wires, bins):
    """各ワイヤーの効率を、ほかのワイヤー（2 本以上ヒット）の平均位置の関数として。"""
    out = {}
    for i, c in enumerate(wires):
        others = np.delete(W, i, 0)
        ok = np.isfinite(others).sum(0) >= 2
        xr = np.nanmean(np.where(np.isfinite(others), others, np.nan), 0)
        k = np.digitize(xr, bins) - 1
        eff, n = np.full(len(bins) - 1, np.nan), np.zeros(len(bins) - 1, int)
        for j in range(len(bins) - 1):
            m = ok & (k == j)
            n[j] = m.sum()
            if n[j] >= 30:
                eff[j] = np.isfinite(W[i][m]).mean()
        out[c] = (eff, n)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run", type=int)
    p.add_argument("--finger-ch", type=int, nargs=2, default=[0, 1])
    p.add_argument("--trig-ch", type=int, default=2)
    p.add_argument("--tmin", type=int, default=1000)
    p.add_argument("--tmax", type=int, default=7500)
    p.add_argument("--x-wires", type=int, nargs="+", default=[25], help="X のワイヤー（既定 25、ログノート）")
    p.add_argument("--y-wires", type=int, nargs="+", default=[13], help="Y のワイヤー（既定 13、ログノート）")
    p.add_argument("--min-wires", type=int, default=None,
                   help="イベントの位置に必要なヒットのあるワイヤーの数（既定 min(3, ワイヤー数)）")
    a = p.parse_args()
    run = a.run
    VIEWS = {vn: dict(v=V_DRIFT[vn], wires=w, extra=[], label=LABEL[vn])
             for vn, w in (("X", a.x_wires), ("Y", a.y_wires))}
    a.tag = f"run{run:06d}_jcu_x{'-'.join(map(str, a.x_wires))}_y{'-'.join(map(str, a.y_wires))}"
    os.makedirs(PLOT_DIR, exist_ok=True)

    r = load_rayraw(1, run)
    flags, _ = load_amq_flags(run, lambda base: rayraw_time(r, base), a.finger_ch, a.trig_ch)
    fb = flags[a.finger_ch[0]] & flags[a.finger_ch[1]]
    nev = len(r)
    print(f"== run {run}: rayraw1 events {nev}, trigger match {flags[a.trig_ch].mean()*100:.2f}%, finger both {fb.sum()}")

    res = {}
    for vname, cfg in VIEWS.items():
        v = cfg["v"]
        X, T0, SIG, TDC = {}, {}, {}, {}
        print(f"-- {vname} {cfg['label']}  v = {v} mm/ns")
        for ch in cfg["wires"] + cfg["extra"]:
            t = first_hit(r, ch, a.tmin, a.tmax)
            TDC[ch] = t
            t0, s, _ = peak(t[fb], a.tmin, a.tmax)
            T0[ch], SIG[ch] = t0, s
            X[ch] = v * NS * (t0 - t)
            eff_f = np.isfinite(t[fb]).mean()
            print(f"   ch{ch:2d}{' (not used)' if ch in cfg['extra'] else '':11s} eff(all) {np.isfinite(t).mean()*100:5.1f}%  "
                  f"eff(finger) {eff_f*100:5.1f}%  T0 {t0:7.1f}  finger sigma {s*NS*v:5.2f} mm")
        W = np.array([X[c] for c in cfg["wires"]])            # (nwire, nev)
        nhit = np.isfinite(W).sum(0)
        nw = len(cfg["wires"])
        min_w = a.min_wires if a.min_wires else min(3, nw)
        good = nhit >= min_w
        xm = np.where(good, np.nanmean(np.where(np.isfinite(W), W, np.nan), 0), np.nan)
        # 残差: x_i - (ほかのワイヤーの平均)、ほかのワイヤーが min_wires-1 本以上のとき
        resid = {}
        for i, c in enumerate(cfg["wires"] if nw >= 2 else []):
            others = np.delete(W, i, 0)
            n_o = np.isfinite(others).sum(0)
            m_o = np.nanmean(np.where(np.isfinite(others), others, np.nan), 0)
            ok = np.isfinite(W[i]) & (n_o >= max(1, min_w - 1))
            d = W[i][ok] - m_o[ok]
            d = d[np.abs(d) < 10]
            mu, sd = np.median(d), 1.4826 * np.median(np.abs(d - np.median(d)))
            n_typ = int(np.median(n_o[ok]))
            sig_wire = sd / np.sqrt(1 + 1 / n_typ)          # σ_res² = σ² (1 + 1/n)
            resid[c] = (d, mu, sd, sig_wire)
            print(f"   residual ch{c}: offset {mu:+.2f} mm, width {sd:.3f} mm -> single-wire sigma ~ {sig_wire:.3f} mm")
        e = edges(xm)
        xf = xm[fb & good]
        print(f"   event position (>= {min_w} wires): {good.mean()*100:.1f}% of events, no hit on any wire "
              f"{(nhit == 0).mean()*100:.1f}%; finger events: mean {np.nanmean(xf):+.2f}, sigma {np.nanstd(xf):.2f} mm")
        print(f"   drift 0 (wire plane, sharp rise) at {e['near']:+.1f} mm -> finger is {-e['near']:.1f} mm from the wires; "
              f"1%-99% of events {e['p01']:+.1f} .. {e['far']:+.1f} mm; drift {e['far']-e['near']:.1f} mm "
              f"({(e['far']-e['near'])/v:.0f} ns) at 99%")
        EB = np.arange(-32, 36, 4.0)
        ex = eff_vs_x(W, cfg["wires"], EB) if nw >= 3 else {}
        if ex:
            print("   efficiency vs position (other wires) [%], x bins " + " ".join(f"{b:+4.0f}" for b in EB[:-1]))
        for c, (eff, n) in ex.items():
            print(f"     ch{c}: " + " ".join("   -" if np.isnan(q) else f"{q*100:4.0f}" for q in eff))
        res[vname] = dict(X=X, W=W, xm=xm, good=good, nhit=nhit, resid=resid, T0=T0, edges=e, v=v, cfg=cfg,
                          effx=(EB, ex), min_w=min_w, tdc=TDC)

    plot(run, res, fb, a)


def plot(run, res, fb, a):
    tag = a.tag
    # 1) ワイヤーごとの位置分布（全イベントと finger）と、残差
    fig, axs = plt.subplots(2, 4, figsize=(20, 9))
    xb = np.arange(-60, 60.5, 1.0)
    for j, (vn, R) in enumerate(res.items()):
        ax = axs[0, 2 * j]
        for c, x in zip(R["cfg"]["wires"], R["W"]):
            ax.hist(x[np.isfinite(x)], xb, histtype="step", label=f"ch{c}")
        ax.axvspan(-HALF, HALF, color="0.92", zorder=0)
        ax.set_title(f"{vn} per wire, all events"); ax.set_xlabel(f"{vn} [mm]"); ax.legend(fontsize=7)
        ax = axs[0, 2 * j + 1]
        for c, x in zip(R["cfg"]["wires"], R["W"]):
            ax.hist(x[fb & np.isfinite(x)], np.arange(-10, 10.25, 0.25), histtype="step", label=f"ch{c}")
        ax.set_title(f"{vn} per wire, finger events (T0: peak at 0)"); ax.set_xlabel(f"{vn} [mm]"); ax.legend(fontsize=7)
        ax = axs[1, 2 * j]
        if R["resid"]:
            for c, (d, mu, sd, sw) in R["resid"].items():
                ax.hist(d, np.arange(-5, 5.05, 0.1), histtype="step", label=f"ch{c}: {sd:.2f} mm (wire {sw:.2f})")
            ax.set_yscale("log"); ax.set_xlabel("x_wire - mean(other wires) [mm]")
            ax.set_title(f"{vn} residuals (all events, >= {R['min_w']} wires)"); ax.legend(fontsize=7)
        else:   # ワイヤー 1 本: 生の first-hit TDC
            tb = np.arange(a.tmin, a.tmax + 25, 25)
            for c in R["cfg"]["wires"]:
                t = R["tdc"][c]
                ax.hist(t[np.isfinite(t)], tb, histtype="step", label=f"ch{c} all events")
                ax.hist(t[fb & np.isfinite(t)], tb, histtype="step", label=f"ch{c} finger events")
                ax.axvline(R["T0"][c], color="k", ls=":", lw=1, label=f"T0 = {R['T0'][c]:.0f}")
            ax.set_yscale("log"); ax.set_xlabel("first-hit TDC [count] (larger = earlier)")
            ax.set_title(f"{vn} first-hit TDC"); ax.legend(fontsize=7)
            s = ax.secondary_xaxis("top", functions=(lambda c: c * NS, lambda t: t / NS))
            s.set_xlabel("[ns]", fontsize=7)
        ax = axs[1, 2 * j + 1]
        nb = np.arange(-0.5, len(R["cfg"]["wires"]) + 1.5)
        ax.hist(R["nhit"], nb, histtype="step", density=True, label="all events")
        ax.hist(R["nhit"][fb], nb, histtype="step", density=True, label="finger events")
        ax.set_xlabel(f"wires with a hit ({vn}: {len(R['cfg']['wires'])} wires)"); ax.legend(); ax.set_title(f"{vn} wire multiplicity")
    fig.suptitle(f"upstream jet chamber (rayraw1), run {run}: per wire")
    fig.tight_layout(); fig.savefig(f"{PLOT_DIR}/{tag}_wires.png", dpi=85); plt.close(fig)

    # 2) イベントの位置、ビームの広がり、X-Y
    X, Y = res["X"]["xm"], res["Y"]["xm"]
    fig, axs = plt.subplots(1, 3, figsize=(20, 6))
    for ax, vn, x in ((axs[0], "X", X), (axs[1], "Y", Y)):
        ax.hist(x[np.isfinite(x)], np.arange(-60, 60.5, 0.5), histtype="step", label="all events")
        h = np.histogram(x[np.isfinite(x)], np.arange(-60, 60.5, 0.5))[0].max()
        ax.hist(x[fb & np.isfinite(x)], np.arange(-60, 60.5, 0.5), histtype="step", label="finger events")
        ax.axvspan(-HALF, HALF, color="0.92", zorder=0, label="active area +-40 mm (doc)")
        e = res[vn]["edges"]
        ax.axvline(e["near"], color="r", ls=":", lw=1, label=f"drift 0 (wires) {e['near']:+.1f} mm")
        ax.axvline(e["far"], color="m", ls=":", lw=1, label=f"99% {e['far']:+.1f} mm")
        ax.set_title(f"{vn}: drift 0 at {e['near']:+.1f} mm, 99% within {e['far']-e['near']:.0f} mm drift")
        ax.set_xlabel(f"{vn} [mm] (mean of wires, finger at 0)"); ax.set_yscale("log"); ax.legend(fontsize=8)
    ok = np.isfinite(X) & np.isfinite(Y)
    hh = axs[2].hist2d(X[ok], Y[ok], bins=120, range=[[-60, 60], [-60, 60]], cmap="viridis")
    axs[2].plot(X[ok & fb], Y[ok & fb], ",", color="r")
    axs[2].add_patch(plt.Rectangle((-HALF, -HALF), 2 * HALF, 2 * HALF, fill=False, ec="w", ls="--", label="+-40 mm"))
    axs[2].set_aspect("equal"); axs[2].set_xlabel("X [mm]"); axs[2].set_ylabel("Y [mm]")
    axs[2].set_title("Y vs X (red: finger events, dashed: active area)"); fig.colorbar(hh[3], ax=axs[2])
    fig.suptitle(f"upstream jet chamber (rayraw1), run {run}: beam profile")
    fig.tight_layout(); fig.savefig(f"{PLOT_DIR}/{tag}_profile.png", dpi=85); plt.close(fig)

    # 3) 効率と位置（ほかのワイヤーで測った位置）: ワイヤーが 3 本以上のときだけ
    if not all(R["effx"][1] for R in res.values()):
        print(f"saved {PLOT_DIR}/{tag}_wires.png, {tag}_profile.png")
        return
    fig, axs = plt.subplots(1, 2, figsize=(16, 5.5))
    for ax, (vn, R) in zip(axs, res.items()):
        EB, ex = R["effx"]
        xc = EB[:-1] + np.diff(EB) / 2
        for c, (eff, n) in ex.items():
            ax.plot(xc, eff * 100, "o-", label=f"ch{c}")
        ax.axvline(R["edges"]["near"], color="r", ls=":", lw=1, label="drift 0 (wires)")
        top = ax.secondary_xaxis("top", functions=(lambda x, n0=R["edges"]["near"]: x - n0,
                                                   lambda d, n0=R["edges"]["near"]: d + n0))
        top.set_xlabel("drift distance from the wire plane [mm]", fontsize=8)
        ax.set_ylim(0, 105); ax.set_xlabel(f"{vn} from the other wires [mm]"); ax.set_ylabel("efficiency [%]")
        ax.set_title(f"{vn}: wire efficiency vs position", pad=22); ax.legend(fontsize=8)
    fig.suptitle(f"upstream jet chamber (rayraw1), run {run}: efficiency vs drift distance")
    fig.tight_layout(); fig.savefig(f"{PLOT_DIR}/{tag}_effx.png", dpi=85); plt.close(fig)
    print(f"saved {PLOT_DIR}/{tag}_wires.png, {tag}_profile.png, {tag}_effx.png")


if __name__ == "__main__":
    main()
