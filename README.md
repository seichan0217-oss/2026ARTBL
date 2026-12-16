# 2026 Ar-TBL イベント解析

AMANEQ・RAYRAWから物理イベントを構築し、TOF・QTC・ADC・DCを解析するC++17 / ROOTフレームワークです。

## イベントビルドの定義

**MCP-PMT（HR ch8）を基準とし、finger（LR ch0・ch1）が両方一致したものを1物理イベントとします。** 窓の端点を含み、採用したヒット・recordは後続イベントで再利用しません。

| 項目 | 採用・照合条件 | 設定・既定値 |
| --- | --- | --- |
| 基準時刻 | HR ch8のleadingを時刻順に処理 | `--event-selection mcppmt_unique` |
| MCPの孤立条件 | 前後の窓内に別のMCP leadingがあれば、近接するヒットを両方とも除外 | `--mcppmt-veto-ns 100`。最近のrun1299/1300は`1000`を指定 |
| finger | 補正後のMCP時刻±10 ns内にLR ch0・ch1がそれぞれちょうど1ヒット必要 | `--coincidence-window-ns 10`、`--finger-hit-policy single` |
| HR ch0〜18 | 各chのオフセット補正後、MCPに最も近い1ヒット | `--hr-sync-window-ns 10`（±10 ns） |
| 追加LR ch3〜47 | 各chのオフセット補正後、MCPに最も近い1ヒット | `--lr-sync-window-ns N`。省略時はHR窓と同じ。比較では`50`・`100`を使用 |
| L0（LR ch2） | 生時刻でMCPに最も近い1ヒット。オフセット補正なし | `--l0-window-ns 4000`（±4 µs） |
| RAYRAW0 | MCPの4 µs前〜同時刻にある最も近いrecord | `--rayraw-window-ns 4000` |
| DC（RAYRAW1/2） | record stampのオフセット補正後、MCP±2 µs内の最も近いrecordを各streamで選択 | `config/drift_chambers.json` → `timestamp_match` |
| オフセット校正 | 全MCP leadingについて±1 µs内の最近傍HR/LRを探し、平均(MCP時刻−対象ch時刻)を加算補正値とする | `--hr-calibration-window-ns 1000`。校正時のヒット再利用は可 |
| 時刻の連続化 | AMANEQの24-bit HBFをboardごとに連続化し、RAYRAW stampの折り返しも補正 | `build_config.amaneq_hbf_epoch`に記録 |

fingerの多重度は、使用済みかどうかによらず窓内の全leadingから数えます。HR・追加LR・L0・RAYRAW・DCの欠損では物理イベントを除外しません。DCは照合recordの内部TDCを全ch・全ヒット保存し、**XY位置の再構成は行いません**。

HR/LRの補正後時刻差は `(生時刻 − MCP時刻) / 1024 + offset`、DCの補正後record時刻差は `(stamp時刻 − MCP時刻) / 1024 − offset` です。実際に使った窓・補正値・入力パスはevent ROOTに保存します。

## event ROOTとTTreeの構造

標準の出力先は `output/001299/events/physics/events.root` のようになります。`events` の**1 entryが1物理イベント**です。

| TTree | 内容 |
| --- | --- |
| `events` | 物理イベント、対応するHR/LRヒット、RAYRAW波形、DC内部TDC |
| `build_config` | 1 entry。入力パス、採用条件、照合窓、時刻基準、ADC換算、schema version |
| `channel_map` | `source`・`channel`・`detector`による配線表 |
| `hr_sync_offsets` | HR ch0〜18の`channel`・校正ペア数`pairs`・加算補正`timestamp_shift_ns` |
| `lr_sync_offsets` | LR ch0〜47の同補正情報。LR ch2の補正値は0 |
| `event_selection_summary` | MCP総数、近接MCP除外数、finger多重・欠損による除外数、採用数 |

### `events`の主なブランチ

`[48]`・`[19]`の添字はch番号です。`[2]`の添字は0＝上流RAYRAW1、1＝下流RAYRAW2です。整数時刻は1 tick＝1/1024 ns、`*_ns`はns単位です。

| 分類 | ブランチ | 形・内容 |
| --- | --- | --- |
| イベント | `event_number`、`timestamp_ticks` | イベント番号、MCP基準時刻（整数tick） |
| コインシデンス | `coincidence_span_ns`、`coincidence_corrected_span_ns` | MCP・LR0・LR1の生時刻／補正後時刻の最大幅 |
| LR | `lr_has_hit`、`lr_timestamp_ticks` | `[48]`。ヒット有無、生時刻 |
| LRの元データ | `lr_entry`、`lr_hit_index` | `[48]`。元AMANEQのentryと、そのentry内のヒット添字 |
| LR時刻差 | `lr_raw_dt_ns`、`lr_dt_ns` | `[48]`。MCPとの差。前者は生時刻差、後者は補正後。LR2は無補正 |
| L0 | `l0_has_hit`、`l0_timestamp_ticks`、`l0_dt_ns` | LR ch2の照合有無・生時刻・MCPとの差 |
| HR | `hr_has_hit`、`hr_timestamp_ticks`、`hr_entry`、`hr_hit_index` | `[19]`。ヒット有無・生時刻・元entry・ヒット添字 |
| HRのQTC | `hr_tot`、`hr_qtc_ns`、`hr_dt_ns` | `[19]`。生TOT、TOT/1024、補正後のMCP時刻差 |
| DC照合 | `jet_has_match`、`jet_entry`、`jet_timestamp_ticks` | `[2]`。照合有無、元recordのentry、record stampの整数時刻 |
| DCのrecord時刻差 | `jet_raw_dt_ns`、`jet_corrected_dt_ns` | `[2]`。stamp−MCPの生時刻差／補正後時刻差 |
| DCのヘッダ | `jet1_event_number`・`jet1_overflow`、`jet2_event_number`・`jet2_overflow` | 元recordの番号とoverflowフラグ |
| DC leading | `jet1_tdc_lead_ch`・`jet1_tdc_lead`・`jet1_tdc_lead_ns`（`jet2_`も同様） | 可変長ベクトル。同じ添字がch番号・生count・ns換算値に対応 |
| DC trailing | `jet1_tdc_trail_ch`・`jet1_tdc_trail`・`jet1_tdc_trail_ns`（`jet2_`も同様） | 可変長ベクトル。全trailingヒットを保持 |
| RAYRAW0 | `rayraw_has_match`、`rayraw_entry`、`rayraw_timestamp_ticks`、`rayraw_event_number`、`rayraw_dt_ns` | 照合有無、元entry、生時刻、record番号、MCPとの差 |
| ADC極値 | `adc_min`、`adc_max` | `[32]`。配線対象chの波形全体の最小値・最大値 |
| ADC波形 | `adc_ch`、`adc_coarse`、`adc` | 可変長ベクトル。同じ添字がch番号・記録された粗時刻値・ADC値に対応 |
| ADC時間軸 | `adc_sample_time_ns`、`adc_time_l0_ns` | `adc`と同じ長さ。各ch先頭サンプルからの時間、L0からの推定相対時間 |

未照合は有無フラグが`false`、時刻・元entryが`−1`、時刻差が`NaN`です。ADC極値の欠損は`−1`、未照合recordの波形・内部TDCベクトルは空です。DCが照合済みでもヒットが空の場合は`jet_has_match=true`で区別できます。

DC内部TDCは **count×0.625 ns** のencoded common-stop値で、record stampやMCP基準の絶対ヒット時刻ではありません。係数は`drift_chambers.json`の`tdc.nominal_tick_ns`を使い、設定JSON・入力パスもROOT内に保存します。

ADCは配線対象chの全サンプルを保持します。`adc_coarse`はsample indexではありません。各chのsample indexは配列内の出現順（先頭＝0）から数えます。75 MHzでは`adc_sample_time_ns = index × 1000/75`です。L0相対時間は`(RAYRAW時刻−L0時刻)/1024 + adc_timestamp_offset_ns − adc_coarse × 1000/75`で、RAYRAW stamp自体は1024 ns刻みです。

## 解析一覧

**物理**は`--from-events`あり、**未選別**はなし、**両方**はどちらの入力でも実行できます。保存済み分布を読む解析も、その分布の入力モードに合わせて指定します。物理イベントの自動ビルドや、別モードへの自動切り替えはありません。

| `--analysis` | 入力 | 内容 |
| --- | --- | --- |
| `tof` | 物理 | TOF分布・相関・カット・フィット。`tof_pairs`も実行 |
| `tof_pairs` | 物理 | TOF4台＋MCP-PMTの全10組のTOF分布・端別QTC相関 |
| `efficiency` | 物理 | 物理イベントを分母とした各ch・RAYRAWの効率 |
| `qtc_landau` | 物理 | 各検出器・各端のQTC分布とLandauフィット |
| `qtc_pair_sums` | 物理 | 同じTOFシンチの両端QTCをスケーリングして加算 |
| `tof_qtc_sums` | 物理 | 補正・加算QTCを使う全10組のQTC–TOF・QTC–QTC相関とフィット |
| `adc_time` | 両方 | 時間／sample index対ADCの波形重ね合わせ |
| `adc_peak_sums` | 物理 | 波形の最小ADCを中心とした任意点数の生ADC和 |
| `adc_baseline` | 両方 | 先頭のbaseline和−指定sample窓内の最小ADCを中心とする和 |
| `adc_baseline_gaussian` | 両方 | 保存済みbaseline分布のGaussianフィット |
| `adc_pedestal_subtract` | 物理 | 選別なし分布でフィットしたGaussianを選別後分布から差し引く |
| `adc_pedestal_template` | 物理 | 実測pedestal形状を選別なし分布で規格化し、選別後分布から差し引く |
| `adc_baseline_pair_sums` | 物理 | 同一イベントのch1＋2・ch5＋6をピーク位置で補正・加算し、pedestalを差し引く |
| `adc_threshold_efficiency` | 物理 | 固定pedestal・倍率を使用し、既定99.865%分位点を閾値として効率を計算 |
| `timestamps` | 未選別 | HR・LR・RAYRAWの時刻出力 |
| `compare` | 未選別 | timestampの照合 |
| `timestamp_diff` | 未選別 | timestampの時刻差 |
| `channel_diff` | 未選別 | HR/LRのch間時刻差・オフセット補正 |
| `interhit_time` | 未選別 | 各chの隣接leadingヒット間隔 |
| `rate_qtc` | 未選別 | 各chのレート・QTC分布 |
| `pmt_qtc_qtc` | 両方 | 同じTOFシンチの両端PMTごとのQTC–QTC相関 |
| `waveforms` | 未選別 | 指定RAYRAW entryの波形 |
| `matched_waveforms` | 未選別 | HR/LRと照合されたRAYRAW波形 |
| `rayraw_pulse_height` | 未選別 | ADC最小・最大・7点和 |
| `lr_lookback` | 未選別 | LR ch2から過去のHR/LR・RAYRAWヒットをスキャン |
| `tof_qtc` | 未選別 | デコード済みヒットを照合したTOF–QTC相関 |
| `tof_adc` | 未選別 | デコード済みヒットを照合したTOF–ADC相関 |
| `adc_qtc` | 未選別 | デコード済みヒットを照合したADC–QTC相関 |
| `pedestal_sum` | 未選別 | 最小ADCを中心とした任意点数の和・pedestal補正・時刻分割フィット |
| `adc_signed_peaks` | 両方 | 「pedestal平均−ADC和」の分布と信号フィット。Poisson-Gammaなどに対応 |
| `adc_pair_sums` | 未選別 | 同一RAYRAW entryのch1＋2・ch5＋6をピーク位置でスケーリングして加算 |

複数の解析は`--analysis tof,qtc_landau`のようにカンマで指定します。`both`は`tof`・`tof_pairs`・`efficiency`、`all`は選択した入力モードに対応する全解析です。全名称は`./artbl --list-analyses`で確認できます。

## ビルドと実行

```bash
cd /group/itdc/tbl/hadron_tbl/Goto/artbl-framework
source /sw/packages/root/6.32.04/bin/thisroot.sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DROOT_DIR=/sw/packages/root/6.32.04/cmake
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
```

`./artbl`はC++実行ファイル`build/artbl`へのリンクです。ROOTと`nlohmann/json.hpp`を使用します。

### イベント構築

```bash
# rawからAMANEQ・RAYRAW0/1/2をデコードし、物理イベントを作る
./build/build_events 1299 --mcppmt-veto-ns 1000 --lr-sync-window-ns 50

# デコード済みROOTを使用し、比較用フォルダへ保存する
./build/build_events 1299 --decoded-dir output/decoded \
  --output-dir output/mcp_isolation_1us_jet_lr50ns \
  --mcppmt-veto-ns 1000 --lr-sync-window-ns 50
```

±100 nsの比較では`--lr-sync-window-ns 100`と別の`--output-dir`を指定します。finger・HR窓は既定の±10 nsを維持します。実行計画だけを確認するときは`--dry-run`を追加します。

| パス | 既定値・規則 |
| --- | --- |
| raw入力 | `/group/itdc/tbl/hadron_tbl/2026ARTBL22/rawdata/2026artbl22/data/00` |
| デコード済み入力 | `--decoded-dir BASE`で`BASE/001299/`を指定 |
| デコード出力 | rawから構築する場合は`OUTPUT_BASE/decoded/001299/` |
| event ROOT出力 | `OUTPUT_BASE/001299/events/physics/events.root` |
| 出力基準ディレクトリ | `--output-dir`省略時はプロジェクトの`output/` |
| DC設定 | `--jet-config`省略時は`config/drift_chambers.json` |

`--output-dir`はrun番号の親ディレクトリです。run1299なら自動で`001299/`が付きます。`build_events RUN`は`framework.json`・`analysis.json`を読まず、CLIとDC設定JSONから構築します。

### 解析実行

```bash
# 保存済み物理イベントのTOF分布と全10組の相関
./artbl 1299 --from-events --analysis tof \
  --output-dir output/mcp_isolation_1us_jet_lr50ns

# 同じ物理イベントのQTC加算・相関
./artbl 1299 --from-events --analysis qtc_pair_sums,tof_qtc_sums \
  --output-dir output/mcp_isolation_1us_jet_lr50ns

# イベント選別なしのADC baseline分布
./artbl 1299 --analysis adc_baseline --decoded-dir output/decoded

# 物理イベントのADC baseline分布
./artbl 1299 --from-events --analysis adc_baseline \
  --output-dir output/mcp_isolation_1us_jet_lr50ns
```

物理解析ではevent ROOTを作ったときと同じ`--output-dir`を指定します。イベント採用条件を変更した場合は、`build_events`を再実行してから解析します。

## 設定ファイル

| ファイル・設定箇所 | 用途 |
| --- | --- |
| `config/framework.json` | `--config`の既定値。TOF組合せ・カット・領域別解析・QTC–TOFフィット・各chの効率設定 |
| `config/analysis.json` | `--analysis-config`の既定値。ADC解析、診断、ヒストグラムなどの設定 |
| `analysis.json` → `adc_baseline` | 和を取る点数`points`、最小値探索の`windows_samples`、Gaussianの`gaussian_fit_range(s)` |
| `analysis.json` → `adc_signed_peaks` | 信号フィットの`model`・`fit_range`、参照pedestal ROOTの`pedestal_roots` |
| `analysis.json` → `adc_baseline_pair_sums` | pedestal・校正ROOT、chペア、信号フィット範囲、規格化範囲、bin幅 |
| `analysis.json` → `adc_threshold_efficiency` | 固定校正`reference_root`、閾値分位点`quantile`、bin幅 |
| `analysis.json` → `detector_correlations` | QTC固定倍率、相関の軸範囲・bin、時間補正フィット |
| `config/qtc_pair_scales_001172.tsv` | run1172を基準に固定したQTCペアの補正倍率 |
| `config/adc_pair_scales_001172.tsv` | run1172を基準に固定したADCペアの補正倍率 |
| `config/drift_chambers.json` | DCのstamp照合窓・オフセット、内部TDC換算、診断用のch・位置換算設定 |
| `config/efficiency_scan.tsv` | runごとのスキャン位置と使用状態 |

### ADC baselineの現在の設定

`adc_baseline`は先頭5点をbaseline和とし、次の窓内の最小値を中心とした5点和を引きます。sample indexは各chの先頭を0とし、**5点すべてが指定窓内に収まる場合だけ採用**します。

| ADC ch | 最小値を探すsample index範囲（両端を含む） |
| --- | --- |
| 1 | 18〜28 |
| 2 | 19〜29 |
| 5 | 22〜32 |
| 6 | 18〜29 |

窓は`config/analysis.json`の`adc_baseline.windows_samples`で変更します。event ROOT内の波形自体は切り詰めません。選別なしの分布は`diagnostics/rayraw0/adc_baseline/`、物理イベントの分布は`adc_baseline/`に保存します。

### ヒストグラムとフィットの指定

| 引数 | 内容 |
| --- | --- |
| `--hist-x-range MIN MAX` | 横軸の表示範囲 |
| `--hist-bin-width WIDTH` | 横軸のbin幅 |
| `--hist-y-range MIN MAX` | 縦軸の表示範囲 |
| `--hist-y-bin-width WIDTH` | 二次元ヒストグラムの縦軸bin幅 |
| `--hist-match 'GLOB'` | 指定したヒストグラム名・画像パスだけに適用 |
| `--qtc-fit-range CH MIN MAX` | QTCのch別フィット範囲。繰り返し指定可 |
| `--adc-peak-model MODEL` | `adc_signed_peaks`の信号モデル。`poisson_gamma`など |
| `--pedestal-points N` | `pedestal_sum`の和を取る奇数点数 |
| `--pedestal-time-slices N` | pedestalを時刻順のイベント数でN分割してフィット |

```bash
./artbl 1299 --analysis adc_baseline --decoded-dir output/decoded \
  --hist-x-range -100 800 --hist-bin-width 5
```

共通の表示設定は`analysis.json`の`histogram_output`にも指定できます。保存済みヒストグラムの再bin化は元bin幅の整数倍に限られます。ch別分布の右上には件数・標準偏差、フィット時にはパラメータとχ²/NDFを表示します。

## DC診断と効率マップ

DC診断は`--analysis`ではなく、`build/`内の専用C++コマンドを使います。各コマンドの引数は`--help`で確認できます。

| コマンド | 内容 |
| --- | --- |
| `plot_drift_chamber_xy` | 未選別record内のX ch25・Y ch13の全ヒット組合せ |
| `plot_jet_mcppmt_timing` | DC record stampとMCPの時刻差・オフセット推定 |
| `plot_jet_tdc_peaks` | 照合済みrecord、または全recordの内部TDC分布 |
| `plot_jet_xy_centered` | 内部TDCピークを原点としたXY診断図 |
| `plot_jet_finger_timing` | L0をstop基準の代理として用いたfinger・内部TDCの比較 |
| `plot_jet_first_hit` | 各面で最大leading TDCを1つ選んだ分布・XY診断 |
| `survey_jet_channels` | 全chのヒット状況・最大TDC・相関・X/Y欠損時の他ch調査 |

```bash
./build/plot_jet_tdc_peaks config/drift_chambers.json \
  output/mcp_isolation_1us_jet_lr50ns/001299/events/physics/events.root \
  output/mcp_isolation_1us_jet_lr50ns/001299/diagnostics/jet_tdc_peaks

./artbl map config/efficiency_scan.tsv --input-dir output \
  --output-dir output/efficiency_map \
  --efficiency-subdir adc_threshold_efficiency \
  --series ac:1 --series ac:2 --stat-errors
```

効率マップの位置は`efficiency_scan.tsv`、各runの結果は`--input-dir`から読みます。`--input-dir`には各runの閾値解析結果がある親ディレクトリを指定します。`ac:1`はch1＋2、`ac:2`はch5＋6です。

## コードの対応

| 場所 | 役割 |
| --- | --- |
| `src/decode/` | AMANEQ・RAYRAWのrawデコード |
| `src/eventbuild/BuildEvents.cc` | イベント選別、HR/LR・RAYRAW・DCの照合、event ROOT出力 |
| `src/eventbuild/JetTdcRecordReader.h` | 照合済みDC recordの全内部TDCをコピー・ns換算 |
| `src/eventbuild/DetectorMapping.h` | 検出器とHR・ADC chの対応 |
| `src/clock/` | 時刻変換、折り返し補正、最近傍検索、ヒット非再利用 |
| `src/driver/` | `artbl`の引数・設定検証、入力モード選択、C++解析コマンドの呼び出し |
| `src/analysis/` | TOF・QTC・ADC・効率の解析 |
| `src/analysis/diagnostics/` | 未選別データ・DCなどの診断 |
| `tests/` | 選別・照合・解析の検証 |
