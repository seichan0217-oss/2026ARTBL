# 2026 Ar-TBL イベント解析

AMANEQ・RAYRAWのデータからイベントを作り、保存したイベントを使うTOF・チャンネル効率と、デコード済みROOTからの各種診断を実行するC++17 / ROOTのオフライン解析です。クイック解析は隣の `goto/` にあります。このプロジェクトのビルドと出力はそれぞれ `build/` と `output/` に入ります。

## 実行

KEKCCでのビルド例です。実行入口・設定検証・解析の実行計画もC++17で実装しています。ビルドにはROOTと `nlohmann/json.hpp`（ROOT同梱版も利用可）を使います。Pythonは不要です。ビルドすると `./artbl` がC++実行ファイル `build/artbl` へのリンクになります。

```bash
cd /group/itdc/tbl/hadron_tbl/Goto/artbl-framework
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DROOT_DIR=/sw/packages/root/6.32.04/cmake
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure

# 現行のデコード済みROOTを入力にして、イベント構築から実行
./artbl 1187 --decoded-dir ../goto/output

# framework.json の raw_dir からデコードして実行
./artbl 1187

# 保存済みのイベントから効率だけ再集計
./artbl 1187 --from-events --analysis efficiency
```

`--config FILE` で別のJSONを指定できます。`--from-events` は保存済みイベントを読み、TOFの信号指定や効率のADC閾値・サンプル選別窓を変えて再集計できます。イベントのトリガーやRAYRAW照合窓・ストリーム・L0照合窓・ADCサンプリング周波数・時刻補正値を変更した場合は再構築します。実行時はCMakeに記録したROOTのパスを使います。`ARTBL_ROOT` で実行時のROOTのインストール先を指定できます。

## イベントの定義

TOFと効率は共通の物理イベントを使います。標準はMCP-PMT（HR ch8）基準の`mcppmt_unique`です。LR ch0・ch1それぞれに固定オフセットを加え、補正後のMCPとの差が±10 ns以内の最も近い未使用leadingを両方取得できた場合に採用します。イベント時刻はHR ch8です。

RAYRAWはイベント時刻の4 µs前から同時刻までで最も近い1件を保存します。`physics.rayraw_stream` で使用する1ストリームを選択します（`default` または `rayraw0` など）。RAYRAWが見つからないイベントも保存します。

時刻は内部で1/1024 nsの整数tickです。物理イベントのROOTには配線表、HR補正値、HR ch0〜18のヒット有無とTDC/QTC、選択したRAYRAWの波形・最小ADCが入ります。HRヒットはHR ch8に対する時刻補正後、前後10 nsの窓で照合します。最小ADCの欠損は−1です。TOF解析はこのROOTを読み、現行マクロと同じフィットとカットを適用します。TOFの信号選択はJSON、ADCのサンプル数とカット範囲は `src/analysis/AnalyzeTof.cc` にあります。

L0は **LR ch2** です。各物理イベントの時刻（LR ch0・1の中点）に対して、`physics.l0_match_window_ns`（既定4000 ns）の前後で最も近いLR ch2のleadingを1件選びます。`lr_timestamp_ticks`・`lr_entry`・`lr_hit_index` はch0・1・2の順で長さ3です。L0時刻は `l0_timestamp_ticks` でも読め、照合有無を `l0_has_hit`、イベント時刻との差を `l0_dt_ns` に保存します。L0未照合でも物理イベントを保存し、その場合の `adc_time_l0_ns` は各サンプルともNaNです。L0未照合のイベントは効率の分母に残し、ADCの分子には加えません。

ADCの時間は、`adc[i]`・`adc_ch[i]`・`adc_coarse[i]` と同じ添字の `vector<double>` で保存します。

| ブランチ | 原点・計算式（ns） |
| --- | --- |
| `adc_sample_time_ns[i]` | 各chの先頭サンプルを0とした時刻。ch内のsample index × `1000 / adc_sample_rate_mhz` |
| `adc_time_l0_ns[i]` | LR ch2（L0）からの相対時刻。`(rayraw_timestamp_ticks - lr_timestamp_ticks[2]) / 1024 + adc_timestamp_offset_ns - adc_coarse[i] × 1000 / adc_sample_rate_mhz` |

既定のサンプリング周波数は75 MHz（1 sample = 13.333… ns）です。`adc_coarse` をトリガーから遡ったサンプル数として換算します。`physics.adc_timestamp_offset_ns` はRAYRAW時刻に加える補正値で、既定は0 nsです。この補正はADCサンプルの時間換算にだけ適用し、RAYRAWの照合先は変更しません。設定値とL0の定義は `build_config` に保存します。ADCの全波形と全波形に対する `adc_min`・`adc_max` も残します。RAYRAW未照合時は2つの時間配列も空です。

RAYRAW timestampは1024 ns刻みで、LR ch2とのずれも未補正です。`adc_time_l0_ns` はこの記録値と設定補正による推定時間であり、13.333 nsの精度でL0と同期できたことを意味しません。L0とADCのcommon-stopの経路差も含め、精密な同期には別途校正が必要です。

効率の分母は保存済みの全物理イベント数です。分子は、HRでは対象chのヒットがあるイベント数、RAYRAW timestampでは照合できたイベント数、RAYRAW ADCでは選択済み波形のうち `-efficiency.adc_lookback_ns <= adc_time_l0_ns <= 0` に入るサンプルだけから各chの最小ADCを求め、それが閾値未満となるイベント数です。既定の選別窓はL0の過去3000 nsから同時刻まで（両端を含む）です。ch1・2・5・6の既定の閾値は500・495・500・495です。窓内にサンプルがないイベントも分母に残し、ADCの分子には加えません。LR ch0・1とHR ch8はトリガー構成chなので100%になります。効率表に出すHR/LRチャンネルは物理イベントの `channel_map` に従います。

`efficiency.tsv` と `efficiency.root` に件数と効率を出力します。`adc_selection.tsv` にchごとの選択サンプル数・窓内サンプルがあるイベント数・ADC条件を通ったイベント数を保存します。ROOTの `events_input` と `rayraw_input` に使用したイベント・RAYRAWのパスを記録し、サンプル選別窓と時間換算設定も保存します。空のイベントROOTではTSVの効率を `NA` とします。

## MCP-PMT基準の重複なし選別を試す

```bash
./artbl 1187 --decoded-dir ../goto/output \
  --config config/framework_mcppmt_unique.json --output-dir output/mcppmt_unique
```

`physics.event_selection = "mcppmt_unique"` はHR ch8（MCP-PMT）を時刻順に処理します。まず全leading MCPヒットに対し、±`hr_calibration_ns`（既定1000 ns）内の最寄りLRヒットからch0・1別に`mean(t_MCP − t_LR)`を求めます。その値を生LR時刻に加え、補正後の差が±`coincidence_ns`（既定10 ns）以内の最も近い未使用ヒットを各chから選び、両方揃った場合に採用します。窓の両端を含み、同距離なら早い生時刻を優先します。不成立の候補はヒットを消費しません。MCPの近接vetoは`mcppmt_veto_ns`を使い、除外された候補で窓は延長しません（0で無効）。

このモードの `timestamp_ticks` はHR ch8の時刻です。LR ch0・1とHR ch8に加え、他のHR、L0（LR ch2）、RAYRAWも採用済みヒットを後続イベントで再利用しません。他のHRは既存の時刻補正と `hr_sync_ns`（既定10 ns）を使い、L0は前後4 µs、RAYRAWは過去4 µsの既存の窓で、残った候補から最も近いものを選びます。L0・RAYRAW未照合でも物理イベントは保存します。ADCの3 µsサンプル選別と75 MHz時間換算も適用します。

`build_config` に `event_selection`・`event_time_reference`・`hit_reuse_policy` を記録します。元の3chの最大幅による方式は `coincidence_span` です。既定の `config/framework.json` とMCP用プリセットは補正付き`mcppmt_unique`を使い、試験結果は上のコマンドにより `output/mcppmt_unique/<run>/` に保存します。CLIのビルダーを直接実行する場合は `--event-selection mcppmt_unique` を指定できます。選別方式を変える場合はイベントを再構築してください。

## フォルダ

- `src/decode/` はDATをデコードします。
- `src/clock/` はAMANEQとRAYRAWを共通の時刻単位に変換します。
- `src/eventbuild/` は共通の物理イベントを構築します。
- `src/driver/` は `artbl` の引数処理、JSON設定検証、解析の実行計画、子プロセスの起動、ログとrun単位の排他ロックを持ちます。`Arguments.cc` がCLI、`Configuration.cc` が設定検証、`AnalysisPlan.cc` が診断解析、`TofConfig.cc` がTOFの設定表、`Execute.cc` が実行順序を担当します。
- `src/analysis/` は物理イベントからのTOF・効率などの解析を持ちます。
- `src/analysis/diagnostics/` はデコード済みROOTを使う既存解析、`common/` は共通の作図処理です。
- `output/<run>/events/physics/events.root` をTOF・効率解析で共用します。
- `output/<run>/tof/`・`output/<run>/tof_pairs/`・`output/<run>/efficiency/` に解析結果を保存します。実行時のJSONと段階ごとのログは同じrunの日時フォルダに入ります。

1runずつ解析し、`artbl map` で複数runの効率を位置表に沿って集約します。配線とTOFのカット値は既存の2026年用実装を引き継いでいます。

`adc_time_l0_ns` を持たない旧イベントROOTや、L0をLR ch0として作成した旧イベントROOTでは再構築が必要です。上記の `--decoded-dir` 指定でイベントを再構築してから、`--from-events` を使用してください。

## goto の既存解析をまとめて流す

既存のC++解析をこのプロジェクト内に移植しました。`../goto` のソースやビルド済みバイナリには依存しません。既存のデコード済みROOTを入力に使う場合だけ `--decoded-dir` を指定します。

```bash
# 解析名の一覧
./artbl --list-analyses

# イベント構築 → 物理TOF・効率 → 既存の診断解析を一括実行
# MCP-PMT基準、LR ch0・1必須、ヒット再利用なしの設定
./artbl 1187 --decoded-dir ../goto/output --analysis all \
  --config config/framework_mcppmt_unique.json --output-dir output/mcppmt_unique

# 全ヒットの診断だけ。イベントは再構築しない
./artbl 1187 --decoded-dir ../goto/output --analysis diagnostics

# 必要な解析だけ。解析名はカンマで並べる
./artbl 1187 --decoded-dir ../goto/output --analysis waveforms,rayraw_pulse_height,lr_lookback

# 実行せずにコマンドを確認（デコード済み入力が必要）
./artbl 1187 --decoded-dir ../goto/output --analysis all --dry-run

# 保存済みイベントから再解析。診断用の入力場所は inputs.json から復元
./artbl 1187 --from-events --analysis all --output-dir output/mcppmt_unique
```

`--analysis` の既定は `both`（物理TOF・全10組のQTC–TOF相関・効率）です。`all` は下表の全解析、`diagnostics` は下表のデコード済みROOTの解析です。診断だけを選んだ場合はイベント構築を省きます。`--decoded-dir` を省くとDATからデコードします。保存済みイベントを使いながら診断も追加する場合は `--from-events --decoded-dir ../goto/output` と併用できます。以前の実行で `inputs.json` がない場合にもこの指定を使います。

| 解析名 | 入力と内容 |
| --- | --- |
| `tof` | 物理イベントROOT。既存のADC・QTCによるTOF、カット・フィット・相関と、`tof_pairs` を実行 |
| `tof_pairs` | 同じ物理イベントROOT。両読みTOF 4台＋MCP-PMTの全10組、端別QTCとの相関・QTCカット前後 |
| `efficiency` | 同じ物理イベントROOT。HR/LR・RAYRAW timestamp・L0過去3 µsのADC効率、TSV・ROOT・PNG/PDF |
| `timestamps`, `compare`, `timestamp_diff` | デコード済みROOT。HR/LR/RAYRAW時刻の出力、照合、時刻差 |
| `channel_diff` | デコード済みAMANEQ。HR/LR各chの時刻差とクロス比較。RAYRAW比較には物理イベント用に選んだストリームを使用 |
| `rate_qtc` | デコード済みAMANEQ。HR/LR各chのレート・QTC分布 |
| `waveforms`, `matched_waveforms` | 各RAYRAWストリームの指定entry、またはHR/LRと照合した波形 |
| `rayraw_pulse_height` | 各RAYRAWストリームのADC最小・最大・7点和。全件、HR/LR照合、旧MCP-PMT一致の分布 |
| `pedestal` | 各RAYRAWストリームの全件ADC分布を専用に作り、ch1・2・5・6のペデスタルをフィット |
| `lr_lookback` | LR ch2を基準にHR/LR全64ch・RAYRAW timestampの過去0〜10 µsをスキャン |
| `interhit_time` | HR/LR各chの隣接leading間隔 |
| `tof_qtc`, `tof_adc`, `adc_qtc` | デコード済みROOTから独自に照合したTOF–QTC、TOF–ADC、ADC–QTC相関 |
| `legacy_efficiency` | 比較用の旧方式。LR ch2過去1.5 µsにあるHR ch8・LR ch0・1一致を分母とする効率 |

`tof` と `efficiency` は共通の物理イベントを使います。別の効率用イベントは作りません。診断は物理イベント採用前の全ヒットを調べるため、`physics.event_selection` による選別を適用しません。特に `legacy_efficiency`、ADC分布の `mcppmt` モード、診断用のTOF相関は、それぞれ旧解析の照合・重複の扱いを引き継いでいます。物理イベントでの効率は `efficiency/` の結果を使ってください。

診断の設定は `config/analysis.json`、イベント構築・物理TOF・効率の設定は `config/framework*.json` です。`--analysis-config FILE` で診断設定を切り替えます。各解析の `arguments` は、そのC++コマンドのオプションの配列です。例えば `waveforms.arguments` に `["--ch", "9", "--x-min", 0, "--x-max", 60]`、`waveforms.entries` に `[0, 1]` と指定できます。各ツールのオプションは `./build/<コマンド名> --help` で確認できます。

`rayraw_pulse_height` は共通の `arguments` に加え、`modes`・`window_ns`・`coincidence_ns` を持ちます。照合窓とHR/LR指定はモードに合わせて組み立てます。`pedestal` の入力は必ず全件・1024binで別に作るため、ADC分布のbinや照合モードを変えても影響しません。既定の `--skip-empty` は空のchをフィットせず `pedestal_status.tsv` に `no_samples` と記録します。サンプルのないストリームでも時刻の解析は継続します。破損データや欠損ヒストグラムはエラーになります。手動のペデスタルフィットも `src/analysis/diagnostics/fit_pedestal_manual.C` にあります。run/ch・範囲・初期値を編集し、必要なら関数の引数で入力ROOTと出力ディレクトリを指定してください。

RAYRAWは既定で見つかった全ストリームを処理します。標準名と番号付きファイルが同じ実体を指す場合は重複しません。`rayraw_streams` を `"physics"` にすると物理イベント用の1ストリーム、`["rayraw0", "rayraw2"]` のような配列にすると指定したストリームだけを使います。

出力は `output/<run>/diagnostics/` 以下です。ボード別は `hr/`・`lr/`、RAYRAW別は `rayraw0/` などに分かれます。各実行の日時フォルダには両方の設定JSON、ジョブごとのログ、実行コマンドと終了コードを記録する `jobs.json` を保存します。失敗したジョブで停止し、該当ログの場所を表示します。

## 位置スキャンの効率マップ

```bash
# フレームワークの効率表から全系列のマップを作る
./artbl map --input-dir output/mcppmt_unique --output-dir output/mcppmt_unique/efficiency_map

# RAYRAW ADC ch1・2・5・6だけ
./artbl map --input-dir output/mcppmt_unique \
  --output-dir output/mcppmt_unique/efficiency_map/rayraw_adc --rayraw-adc

# 別の位置表・系列を使う
./artbl map config/efficiency_scan.tsv --series hr:8 --series rayraw:1
```

位置表は移植時点の `goto/config/efficiency_scan.tsv` を `config/efficiency_scan.tsv` にコピーしています。Google Sheetsとの自動同期はしません。入力は既定で `<input-dir>/<run>/efficiency/efficiency.tsv`、出力はPNG/PDF・ROOT・`efficiency_map.tsv`・`runs.tsv` です。`--efficiency-subdir` でrun内の相対ディレクトリを変更できます。

`exclude` は除外し、同じ位置の複数runは分子・分母をそれぞれ合算して効率を計算します。未解析runと分母0件のrunは `runs.tsv` に区別して記録します。利用可能なrunだけで作成できるため、全runが揃う前のマップにも使えます。異なるイベント選別やADC閾値の結果を混ぜないよう、同じ設定の出力ディレクトリを指定してください。

## 両読みTOF 4台とMCP-PMTの全10組のQTC–TOF相関

`tof_pairs` は保存済みの物理イベントを読み、TOF同士6組とTOF–MCP-PMTの4組を集計します。各組はその2検出器のTDCが揃ったイベントを使います。両読みTOFは両端とも必要です。検出器の時刻は両端の `hr_dt_ns` の平均、MCP-PMTは1本のTDC時刻です。`detectors` のリスト順で先の検出器をstart、後をstopとし、TOFは **stop時刻 − start時刻** です。

時刻はイベント構築時のHR ch8に対する平均オフセット補正後の値です。未補正timestampによるTOFも `events.tsv` の `tof_raw_ns` に保存します。QTCは端ごとに表示し、単位はnsです。

chはイベントROOTの `channel_map` から名前で解決します。現在のマップは以下です。HR ch15は `qt_unused` です。

| 検出器 | TDC HR ch（端1・端2） | QTC HR ch（端1・端2） |
| --- | --- | --- |
| `tof_1st_40mm` | 0・1 | 9・10 |
| `tof_1st_50mm` | 2・3 | 11・12 |
| `tof_2nd_50mm` | 4・5 | 13・14 |
| `tof_1st_120mm` | 6・7 | 16・17 |
| `mcppmt` | 8 | 18 |

```bash
# 保存済みの物理イベントから、この解析だけを実行
./artbl 1187 --from-events --analysis tof_pairs \
  --config config/framework_mcppmt_unique.json --output-dir output/mcppmt_unique

# 構築から行う場合
./artbl 1187 --decoded-dir ../goto/output --analysis tof_pairs \
  --config config/framework_mcppmt_unique.json --output-dir output/mcppmt_unique
```

`--analysis tof` は既存TOFとこの全10組を実行し、`both`・`all` にも含まれます。出力は `<output-dir>/<run>/tof_pairs/` です。

QTCカットは使用するフレームワークJSONの **`tof_pairs.qtc_cuts_ns`** に、マップの端名をキーとして `[下限, 上限]` を設定します。判定は `下限 ≤ QTC < 上限`、`null` はその側の境界を設けません。既定は全端 `[null, null]` です。以下は設定方法の例です。

```json
"qtc_cuts_ns": {
  "tof_1st_40mm_1": [20, 80],
  "tof_1st_40mm_2": [20, 80],
  "mcppmt": [240, 360]
},
"pair_qtc_cuts_ns": {
  "tof_1st_40mm__mcppmt": {
    "mcppmt": [260, 340]
  },
  "tof_1st_40mm__tof_1st_50mm": {
    "tof_1st_40mm_1": [null, null]
  }
}
```

`pair_qtc_cuts_ns` は組ごとの上書きです。キーは `start検出器名__stop検出器名` で、`detectors` の順序に合わせます。省略した端は共通設定を使い、`[null, null]` でその組だけ共通カットを解除できます。

カット後の集計では、**その組に含まれる端の有効なQTCカットをすべて満たす**ことを要求します。カットを有効にした端でQTCヒットがない場合は不通過です。カット無効の端の欠損はTOFの採用に影響しませんが、その端のQTC相関図には入りません。QTCヒットがあり値が0の場合は有効な測定値として扱います。

各組の `__qtc_tof_before_fit.png/pdf` はフィット前、`__qtc_tof_after_fit.png/pdf` はフィット曲線・パラメータを重ねた後の図です。それぞれ各端を行、QTCカット前後を列にしています。従来名の `__qtc_tof.png/pdf` にもフィット後と同じ図を保存します。横軸はその端のQTC、縦軸は共通の検出器間TOFです。各行のカット前後で色の尺度を揃え、設定したQTC境界を赤い破線で示します。`__tof.png/pdf` は同じ組のTOF 1次元分布のカット前後比較です。

- `tof_pairs.root`：全10組の相関72枚（36端×前後）、TOF 20枚（10組×前後）。
- `detector_map.tsv`：入力ROOTから解決したTDC/QTCのch対応。
- `pair_cuts.tsv`：各組で実際に適用した端別カット。
- `summary.tsv`：各組の物理イベント数、TDCが揃った件数、全QTCが揃った件数、カット通過件数。
- `events.tsv`：イベント番号、組、両検出器の時刻、TOF・未補正TOF、各端のQTC、カット判定。
- `selection.tsv`：実行時にJSONから生成した検出器・カット設定。

表示軸は `tof_pairs.tof_axis`・`qtc_axis` の `bins`・`min`・`max` で指定します。既定はTOFが−10〜10 ns・200bin、QTCが0〜400 ns・400binです。表示範囲外のイベントもROOTのunderflow/overflowとイベント表に残します。`plots: false` とすると画像を省いてROOT・表だけを出力します。QTCカットや表示軸の変更は `--from-events` で再集計できます。

## ADC和・ペデスタル校正と符号付きピーク解析

ADC信号のピークfitは `--analysis adc_signed_peaks` に統一しています。絶対値のADC分布とその専用fitは廃止しました。現在の変換は `x = 参照ペデスタルGaussian mean − 対象runのN点ADC和` で、負の値も残します。sigmaは差し引きません。

保存済みの**物理イベント**で同じ分布を作る場合は、入力を明示して実行します。

```bash
./artbl 1172 --from-events --analysis adc_signed_peaks --adc-peak-source physics
```

`output/001172/events/physics/events.root` の `events` treeを読み、RAYRAW照合済みイベントのADC波形を使います。固定run1173ペデスタルGaussian平均から、設定時間窓内の最小値を中心とした5点和を引きます。現在の時間窓は先頭サンプル基準250〜400 ns、75 MHzです。最小値と前後2点がすべて窓内にある場合だけ採用し、負の補正値も保持します。L0・QTC・ADCの追加カットはありません。保存イベントの選別条件・重複の扱いを引き継ぎます。`--from-events` ではデコードやイベントビルドを実行しません。これを省略すると通常のイベントビルドから実行します。

物理イベント版の出力は `output/001172/adc_signed_peaks/`（PNG・PDF・TSV・ROOT）です。RAYRAW全件の結果は従来の `diagnostics/rayraw0/adc_signed_peaks/` に残ります。`--adc-peak-model gaussian` などのモデル指定も共通です。ROOTに入力イベントパス、イベントビルド設定、物理イベント総数・RAYRAW照合件数、ch別波形件数・有効和・窓端による除外数を保存します。`adc_signed_peaks.pedestal_roots` はイベントに用いたRAYRAW streamの固定校正を指定してください。既定の入力は引き続き `--adc-peak-source rayraw` です。

`AdcPeakFit.h` にGaussian・Landau・Gamma・Poisson-Gaussian・Poisson-Gammaの型、関数宣言、実装と符号付きヒストグラム変換をまとめています。信号解析の入口は `AnalyzeAdcSignedPeaks.cc` です。fitモデルと範囲は `analysis.json` の `adc_signed_peaks.model`・`fit_range` で指定します。

```bash
./artbl 1172 --analysis adc_signed_peaks
```

ペデスタルのGaussian校正を作る `--analysis pedestal_sum` は残しています。各RAYRAW entry・chの指定窓内で最小ADCを探し、その前後を含む奇数N点の和を求めます。5点なら前2点＋最小点＋後2点です。同じ最小値が複数なら最初を選び、全点が取れないものは除外します。

```bash
./artbl 1173 --analysis pedestal_sum --pedestal-points 5 --decoded-dir output/decoded
# 別runをGaussian参照にして対象runの生ADC和を保存
./artbl 1172 --analysis pedestal_sum --pedestal-run 1173 --decoded-dir output/decoded
```

`pedestal_sum` は `pedestal_sum.root` に参照・対象の生N点和、Gaussian関数・fit結果、`adc_corrections` treeのentry・channel・raw_sum_adcを保存します。`pedestal_sum.tsv` に有効件数、mean・sigmaと誤差、fit範囲、χ²/NDFなどを記録し、`pedestal_sum_fit_chN*.png/pdf` にGaussian校正図を出します。対象信号の補正分布は `adc_signed_peaks` で作ります。

ch別ヒストグラムの統計・fit凡例は `src/analysis/common/HistogramLegend.h` に統一しています。個別図・一覧図とも右上の `TLegend` にEntriesとStdDevを表示し、fit曲線がある場合は全パラメータ（誤差・固定の区別）、fit範囲、χ²・NDF・χ²/NDFを加えます。尤度fitはDeviance/NDFと表示します。Entriesは表示範囲で切らないROOT全体の件数です。StdDevはズームを一時解除して計算し、元の範囲を復元します（underflow/overflowの扱いはROOTの統計設定に従います）。2次元ヒストグラムではStdDev X/Yを表示し、ADC波形重ね合わせではEvents（波形数）とEntries（サンプル数）を区別します。fitのSigmaとデータのStdDevは別項目です。

解析図の保存には `saveHistogramCanvas(canvas, path)` または既存の `saveDetail` を使ってください。ヒストグラム上部の余白には、入力種別・サンプル範囲などの補足文を表示しません。ROOTのタイトルと `artbl::plot::plotTitleName` を名前に設定した主見出し、軸ラベル、右上の統計・fit凡例、描画枠内の注記は残します。分割pad内を含めて保存直前に凡例を作り、既存の系列名と線の色を引き継ぎます。PNG・PDF・ROOT canvasで共通の配置になり、繰り返し保存しても凡例を重複させません。保存済みのヒストグラム値やfit条件は変更しません。既存の画像に反映する場合は各解析を再実行します。

ACのイベント内baseline補正分布は `--analysis adc_baseline` で作れます。各chの先頭5サンプル（sample index 0〜4）の和から、指定窓内の最初の最小値と前後2サンプルの和を引きます。5点すべてが指定sample indexの窓内にある場合だけ採用し、負の差分を保持します。run1173のGaussian平均を引く処理とは別で、各イベント自身のbaselineを使います。fit・絶対値・スケーリングはありません。

既定の窓はsample indexでch1＝18〜28、ch2＝19〜29、ch5＝22〜32、ch6＝18〜29（両端を含み、ch1・2・5は11点、ch6は12点）です。75 MHzでの時間窓はそれぞれ240〜373.333… ns、253.333…〜386.666… ns、293.333…〜426.666… ns、240〜386.666… nsです。5点和の中心として有効な最小値位置はch1＝20〜26、ch2＝21〜27、ch5＝24〜30、ch6＝20〜27です。時刻は各chの先頭サンプルを0 nsとする75 MHzのsample indexから計算します。設定は `adc_baseline.points` と `adc_baseline.windows_samples` で、`adc_sample_window_ns` の共通窓はこの解析には使いません。

`config/analysis.json`（`--analysis-config` 指定時はそのファイル）の窓を整数のsample indexで直接指定します。先頭は0で、両端を含みます。サンプリング周波数を変えても選択するindexは変わりません。

```json
"adc_baseline": {
  "points": 5,
  "windows_samples": {
    "1": [18, 28],
    "2": [19, 29],
    "5": [22, 32],
    "6": [18, 29]
  }
}
```

旧設定 `windows_ns` は読み込み時にindexへ換算して互換対応します。`windows_samples` との併記はエラーです。解析バイナリの直接実行では `--sample-window CH FIRST_INDEX LAST_INDEX` を繰り返し指定できます。TSVの時間窓はindexから換算したns値として、indexの境界も従来どおり保存します。

```bash
# run1172: 保存済みの物理イベント
./artbl 1172 --from-events --analysis adc_baseline

# run1173: ペデスタルrunのRAYRAW全件（ADCを持つrayraw0）
./artbl 1173 --analysis adc_baseline --adc-baseline-source rayraw \
  --decoded-dir output/decoded --analysis-config config/analysis_ac_baseline.json
```

物理イベントの出力は `output/001172/adc_baseline/`、ペデスタルは `output/001173/diagnostics/rayraw0/adc_baseline/` です。各runの `adc_baseline_subtracted.png/pdf` に4chを並べ、`adc_baseline_subtracted_chN.png/pdf` を個別に出力します。標準図の表示範囲は中央99.8%を基準に余白を加え、`adc_baseline_subtracted_full_log.png/pdf` には全occupied binを対数表示します。表示範囲によるイベントカットはなく、ROOTは正負すべての値を保持します。`adc_baseline.tsv` に有効件数とbaseline不足・窓外・不完全5点和の除外数を記録します。`adc_baseline.root` の `adc_baseline_values` treeに元entry、物理event番号、ch、baseline和、最小値周辺和、差分と最小値のsample index・時刻を保存します。

保存済みのbaseline差分をGaussianでχ² fitする場合は次を実行します。RAYRAW波形の再読取りやイベントビルドは行いません。

```bash
./artbl 1173 --analysis adc_baseline_gaussian --adc-baseline-source rayraw \
  --analysis-config config/analysis_ac_baseline.json
```

出力は `output/001173/diagnostics/rayraw0/adc_baseline_gaussian/` です。`adc_baseline_gaussian.png/pdf` に4chのfitを並べ、`adc_baseline_gaussian_chN.png/pdf` に各chを出します。TSV・ROOTにはfit範囲、mean・σとfit誤差、χ²/NDF、収束・共分散状態を保存します。規格化・mean・σの3パラメータを自由にfitし、空binを除いた観測誤差によるχ²を使います。自動範囲はch別の0.5〜99.5%分位点のbin端です。手動範囲は `adc_baseline.gaussian_fit_range: [-50, 70]`、ch別の上書きは `gaussian_fit_ranges: {"2": [-80, 80]}` の形で指定します。これらはADC和の単位で、波形の時間窓とは独立です。fit範囲外や負側のヒストグラム値もすべて保持します。元のfitなしの図・ROOTは更新しません。

ペデスタルrunを時刻順に件数で5等分し、各区間をGaussianでχ² fitするには次を実行します。

```bash
./artbl 1173 --analysis pedestal_sum --decoded-dir output/decoded \
  --pedestal-time-slices 5 --analysis-config config/analysis_pedestal_time_slices.json
```

この専用設定は固定run1173校正と同じ全波形の最小値周辺5点和、ch1・2・5・6、共通fit範囲2400〜2600 ADCを使います。24bit RAYRAW timestampをunwrapして時刻順（同時刻はROOT entry順）に並べ、ADCの有効窓選別を行う前の件数で分割します。端数は先頭の区間から1件ずつ配り、時刻がないentryは除外して件数を記録します。等時間幅の分割ではありません。

出力先は `output/001173/diagnostics/rayraw0/pedestal_sum_time_slices_5/` です。`pedestal_time_slices_chN.png/pdf` に5区間のfitを並べ、`pedestal_means.png/pdf`・`pedestal_sigmas.png/pdf` に時刻に対するmean・σとfit誤差を出します。表 `pedestal_time_slices.tsv` に区間時刻、イベント数、有効和、fit範囲、mean・σ・誤差、χ²/NDFを記録します。`pedestal_time_slices.root` の `time_partitions` treeで元entryと区間の対応を確認でき、`slice_N_` で始まるファイルには各区間の通常のGaussian校正結果を保存します。固定校正ROOTは更新しません。区間数は `--pedestal-time-slices N` または `pedestal_sum.time_slices`（既定1）で指定します。分割した校正は時間安定性の診断用で、信号解析と同時に指定せず個別に実行してください。

設定は `analysis.json` の `pedestal_sum.points`・`reference_run`・`reference_decoded_dir`・`arguments` です。`--fit-min`・`--fit-max` は和のADC単位で指定します。`pedestal_sum` はデコード済みROOTならAMANEQなしでも使えます。現在の `adc_signed_peaks` は、末尾の固定参照設定によりrun1173の既存5点ペデスタルROOTを使用します。

## QTC同士の相関

`--analysis tof_pairs`（および `tof`・`both`・`all`）は、TOF間のPMT1同士・PMT2同士（6組×2＝12通り）と、各TOFのPMT1・PMT2それぞれ対MCP-PMT（4台×2＝8通り）の計20通りのQTC相関も作ります。PMT番号は端名の `_1`・`_2`、QTCのchはイベントROOTの `channel_map` から取得します。異なる番号同士と、同一TOF内のPMT1対PMT2は含めません。

同じ物理イベント内に**比較する2本のQTCヒットがある**ことを条件とし、そのTOFのTDCが両端とも揃う追加条件は設けません。QTC=0はヒットがあれば有効です。横軸は設定順で先の検出器、縦軸は後の検出器のQTC（どちらもns）です。既定の配置ではMCP-PMTが縦軸になります。

出力は通常の `tof_pairs/` と各 `tof_pairs/regions/<領域名>/` に追加します。

- `<検出器組>__qtc_qtc.png/pdf`：行がPMT1・PMT2、左列が端別QTCカット前、右列がカット後。比較する2本にだけ、既存の共通／組別QTCカットを適用します。ほかの端のQTCカットはこの相関を制限しません。
- `qtc_qtc.root`：20通り×カット前後の40個のTH2Dとイベント数・選別条件。
- `qtc_qtc_summary.tsv`：両軸の端名・ch・有効カット・対象イベント数・QTCが揃った数・カット通過数。
- 領域を指定した場合、`regions/comparison/<検出器組>__qtc_qtc_regions.png/pdf` に全イベント・各領域を横に並べた比較図を保存します。各行で色の尺度を揃えます。

両軸の範囲とbin数は `tof_pairs.qtc_qtc_axis`（既定は0〜800 ns・400bin）を使います。QTC–TOF用の `qtc_axis` とは独立しています。QTC同士の相関は最大100万セルとし、bin数は各軸1〜1000です。軸範囲外もROOTのunderflow/overflowと件数に含めます。`plots: false` ではROOTと表だけを出力します。保存済みイベントからの再実行は、次節のコマンドと同じです。

## MCP QTC・TOFの領域別解析

`tof_pairs.regions` に複数の矩形領域を指定すると、各領域を通った**同じイベント集合**に対して全10組のTOF・QTC相関、TOF分布、フィットを作ります。領域を選ぶTOFは `reference_pair` のstop平均TDC時刻 − start平均TDC時刻（`hr_dt_ns`）です。これはslewingフィットによる補正前の値です。`qtc_side` はその組に属する端名です。

```json
"regions": [
  {"name": "region_a", "reference_pair": "tof_1st_40mm__mcppmt", "qtc_side": "mcppmt", "qtc_ns": [160, 240], "tof_ns": [-1, 0]},
  {"name": "region_b", "reference_pair": "tof_1st_40mm__mcppmt", "qtc_side": "mcppmt", "qtc_ns": [320, 360], "tof_ns": [-1.2, -0.4]},
  {"name": "region_c", "reference_pair": "tof_1st_40mm__mcppmt", "qtc_side": "mcppmt", "qtc_ns": [320, 360], "tof_ns": [-0.4, 1.0]}
]
```

単位はns、下限以上・上限未満、`null` は開いた境界です。B/Cの −0.4 ns はCに入ります。参照組のTDC（両読みは両端）と指定QTCのヒットを必須とし、各イベントの値そのもので判定するため、表示軸の外でも選別できます。複数領域は独立判定で、重なる領域には同じイベントが入ります。既存の端別QTCカットは、領域で選別した後に各組へ適用します。最大32領域、既定の空リストでは従来の出力だけです。

run 1172のvetoなしイベントを再利用する設定例は `config/framework_1172_qtc_regions.json` です。このファイルは当該出力の実行時設定を基に作成しています。

```bash
./artbl 1172 --from-events --analysis tof_pairs \
  --config config/framework_1172_qtc_regions.json \
  --output-dir output/001172_noveto
```

出力先は `tof_pairs/regions/<領域名>/` で、各領域に通常と同じ全10組の図・ROOT・表を保存します。図のタイトルにも領域名を表示します。`selected_events.tsv` は領域通過イベント番号と選別に使ったQTC・TOF、`region.tsv` は実際の境界です。参照TDC以外の欠損で、その組の分布に入らない場合もあります。

`tof_pairs/regions/comparison/` に領域の境界図、各組のTOF重ね描き（件数と規格化分布を左右に表示）、領域通過件数 `summary.tsv`、比較ROOT `comparison.root` を保存します。重ね描きは端別QTCカット前後を別ファイルとし、規格化はunderflow/overflowを含む件数で割ります。各組のTDCが揃った件数が凡例のNです。`plots: false` では画像を省きます。元の全イベントの結果は `tof_pairs/` 直下にも出力します。

## QTC–TOFの3パラメータフィット

各端・各組のQTC–TOF相関を `a + b / sqrt(QTC - pedestal)` でフィットします。既定は **a・b・pedestalの3パラメータを自由にする**設定です。カット前後にそれぞれ適用します。

QTCのbinごとにTOF平均と平均の標準誤差を求め、誤差付きの点を重み付き最小二乗法でフィットします。既定では5件以上のbin、6点以上を使います。誤差0のbinを除き、TOF平均は表示の縦軸範囲外も含む全TOF値から計算します。横軸は通常bin内で指定のフィット範囲にある点を使います。

フレームワークJSONの `tof_pairs.fit` が共通設定です。`range_ns` はフィットするQTC範囲、`pedestal_ns` は自由フィット時の初期値です。

```json
"fit": {
  "enabled": true,
  "range_ns": [null, null],
  "min_bin_entries": 5,
  "min_points": 6,
  "pedestal_ns": 0,
  "fix_pedestal": false,
  "pedestal_limits_ns": [null, null]
},
"fit_by_side": {
  "mcppmt": {"range_ns": [200, 380]}
},
"fit_by_pair": {
  "tof_1st_40mm__mcppmt": {
    "mcppmt": {"range_ns": [240, 360]}
  }
}
```

範囲は設定例で、既定は共通の `[null, null]` です。端別、組別の順で共通設定を上書きします。`fix_pedestal: true` なら `pedestal_ns` に固定します。`pedestal_limits_ns` は自由フィットの許容範囲です。未指定の場合、下限は使用する最初のQTC binの下端から `max(100 ns, フィット幅×10)` を引いた値、上限は最初のbinの下端よりわずかに小さい値です。常に `QTC > pedestal` を保ち、適用した境界も結果表に記録します。bの正負は制限しません。

フィット前の図は相関ヒストグラムとQTCカット線を表示します。フィット後の図にはTOF平均の点・フィット曲線・結果を重ね、別ファイルに保存します。`fit_results.tsv` は全72行（36端×カット前後）で、a・b・pedestalと誤差、χ²、ndf、確率、ROOTの終了コード・共分散状態・フィット範囲を保存します。`fit_settings.tsv` は各組・端に展開した設定です。ROOTにも各 `__profile`、`__fit_points`、有効な `__fit`、試行した `__fit_result` を保存します。

結果の `status` は `ok`・`insufficient_points`・`fit_failed`・`poor_covariance`・`pedestal_at_limit`・`invalid_pedestal_bounds`・`disabled` を区別します。`ok` は数値的な収束を示し、関数がデータを十分説明するかはχ²/ndfや図で確認してください。境界到達・共分散不良の曲線は橙、通常の曲線はマゼンタです。

## 採用済みMCP-PMTから100 nsの除外窓

`physics.mcppmt_veto_ns` の既定を100 nsにしています。採用済みイベントの **HR ch8の時刻** を起点に、同時刻から100 ns後までのMCP-PMTヒットを次のイベントに採用しません。ちょうど100 nsを含み、1/1024 nsでも100 nsを超えれば通常の照合を試みます。除外したヒットで窓は延長しません。LR ch0・1が揃わず不採用になった候補も除外窓を開始しません。

`mcppmt_unique` では除外判定をLR選択・消費より先に行うため、除外したMCP-PMTはLRヒットを消費しません。両LR必須・最近傍の未使用ヒットという既存条件も適用します。`coincidence_span` の物理イベントにも同じHR ch8基準の除外を適用します。元の全ヒットを調べる診断には適用しません。

値を0にすると除外窓を無効化できます。`build_events` の直接実行では `--mcppmt-veto-ns 100` を指定します。`build_config` に `mcppmt_veto_ns` と `mcppmt_veto_policy` を保存します。

この選別はイベント構築時の条件です。既存ROOTへ適用するには `--from-events` を外して再構築してください。

```bash
./artbl 1187 --decoded-dir ../goto/output --analysis tof_pairs,efficiency \
  --config config/framework_mcppmt_unique.json --output-dir output/mcppmt_veto_100ns
```


`--analysis adc_signed_peaks` は `pedestal_sum.root` の対象runの生ADC和を使い、`x = 参照pedestal runのGaussian平均 − 生N点和` の分布を作ります。σのオフセットと絶対値は使わず、負側も保存します。pedestal Gaussianは保存済み参照runのfitを再利用し、対象runのpedestalを再fitする処理ではありません。Landauは `config/analysis.json` の `adc_signed_peaks.fit_range`（現在 `[50, 600]`、N点和ADC counts）でχ² fitします。

```bash
./artbl 1172 --analysis adc_signed_peaks --from-events \
  --output-dir output/pedestal_sum_5_sigma1
```

出力先は `diagnostics/rayrawN/adc_signed_peaks/`、図は `adc_signed_peaks_chN.png/pdf` と `_log`・`_full_log`、表は `adc_signed_peaks.tsv`、ROOTは `adc_signed_peaks.root` です。既存の絶対値分布と別に保存します。ROOTには変換後の対象／参照分布、生和、参照Gaussianとfit結果、Landauとfit結果、引いた平均値・式を記録します。表の差は参照pedestal中心0からLandauの実際の最頻値までのADC差です。誤差は独立した参照runのGaussian平均誤差とLandau位置誤差の二乗和で、同一run・参照不明・パラメータ制限時は `NA` です。モデルやfit範囲による系統誤差は含みません。ROOTの収束状態 `ok` は分布にモデルが十分適合する保証ではないため、χ²/NDFと図も確認してください。


符号付きADCのモデルは `--adc-peak-model gamma` でGamma分布に切り替えられます。`config/analysis.json` の `adc_signed_peaks.model`（`landau` / `gamma` / `gaussian` / `poisson_gaussian` / `poisson_gamma`）でも選択でき、`fit_range` が各モデル共通のfit範囲です。旧設定の `landau_range` は `fit_range` がない場合に引き継ぎます。

```bash
./artbl 1172 --analysis adc_signed_peaks --adc-peak-model gamma --from-events \
  --output-dir output/pedestal_sum_5_sigma1
```

Gammaでは原点をpedestal中心の0に固定し、規格化N、形状k > 1、スケールθ > 0の3パラメータをfitします。密度は `N*x^(k-1)*exp(-x/θ)/(Γ(k)*θ^k)`（x > 0）、各binの予測はその積分です。Peakは平均kθではなく最頻値 `(k-1)θ` とし、誤差にはkとθの共分散を含めます。

Gammaの出力先は `diagnostics/rayrawN/adc_signed_peaks_gamma/` で、`adc_signed_peaks_gamma_chN.png/pdf`・`_log`・`_full_log`、`adc_signed_peaks_gamma.tsv`、`adc_signed_peaks_gamma.root` を生成します。表に形状k、スケールθ、最頻値と誤差、χ²/NDF、pedestalからの差を記録します。Landauの出力は保持します。モデルの収束と適合度を区別し、χ²/NDFと図を確認してください。


`--adc-peak-model gaussian` で同じ符号付きADC分布の信号ピークをGaussianにχ² fitできます。規格化・平均・σの3パラメータをfitし、Peak−pedestalは平均（Gaussianの最頻値）で評価します。参照pedestal runのGaussianと、対象runの信号Gaussianは別のfitです。`adc_signed_peaks.fit_range`（現在50〜600 ADC）を使い、RAYRAWエントリからの同じ分布を解析します。

```bash
./artbl 1172 --analysis adc_signed_peaks --adc-peak-model gaussian --from-events \
  --output-dir output/pedestal_sum_5_sigma1
```

出力先は `diagnostics/rayrawN/adc_signed_peaks_gaussian/` です。`adc_signed_peaks_gaussian_chN.png/pdf`・`_log`・`_full_log`、`adc_signed_peaks_gaussian.tsv`（平均・σ・誤差・χ²/NDF・pedestalからの差）、`adc_signed_peaks_gaussian.root` を保存します。元のLandau・Gammaの出力は保持します。


`--adc-peak-model poisson_gaussian` は離散個数とGaussian分解能の畳み込みを評価します。

`f(x) = A * Σ[n=0..∞] Poisson(n; λ) * Normal(x; n*g, σ)`

pedestal中心は0に固定し、規格化A、平均個数λ、1個あたりのADC量g、Gaussian幅σの4パラメータをχ² fitします。σはnによらない共通の幅です。n個の応答を加えたときの幅がsqrt(n)で増えるモデルではありません。モデル平均はλg、分散はλg²＋σ²です。λとgはこの仮定でのモデルパラメータとして扱います。

```bash
./artbl 1172 --analysis adc_signed_peaks --adc-peak-model poisson_gaussian --from-events \
  --output-dir output/pedestal_sum_5_sigma1
```

`adc_signed_peaks.fit_range`（現在50〜600 ADC）を使い、出力は `diagnostics/rayrawN/adc_signed_peaks_poisson_gaussian/` に別保存します。図・TSV・ROOTのstemは `adc_signed_peaks_poisson_gaussian` です。TSVにはλ・g・σと誤差、モデル平均、fit範囲内での密度の最頻値と誤差、χ²/NDFを記録します。平均λgと最頻値は区別します。最頻値の誤差は共分散による数値伝播で、最頻値が範囲端に達する場合や、パラメータ誤差程度の変化で最大の山が切り替わる場合は `NA` とし `mode_error_unavailable` を記録します。fitのパラメータ制限、失敗、参照runの独立性については他モデルと同じ状態判定を使います。

各binでGaussianを積分し、Poisson和は寄与が無視できる十分遠くまで計算します。ROOTの曲線は関数式として保存し、新しいROOTプロセスでも評価できます。従来どおりRAYRAW各エントリからのN点和分布であり、物理イベントのcoincidence選別を追加する処理ではありません。


ADCスケールのfitを省く場合は `--adc-peak-fixed-gain 1` でgを1に固定します。元のADC分布と横軸は換算せず、規格化・Poisson平均λ・Gaussian幅σの3パラメータだけをfitします。固定値はROOTの `fixed_gain_adc_per_count` と `fixed_parameters` に記録し、表のgain誤差は0です。

```bash
./artbl 1172 --analysis adc_signed_peaks --adc-peak-model poisson_gaussian \
  --adc-peak-fixed-gain 1 --from-events --output-dir output/pedestal_sum_5_sigma1
```

この場合の出力は `diagnostics/rayrawN/adc_signed_peaks_poisson_gaussian_unscaled/` に別保存します。設定ファイルの `adc_signed_peaks.fixed_gain` でも固定でき、省略・nullなら従来どおりgを自由にfitします。固定したgainはfit自由度から除外します。


`--adc-peak-model poisson_gamma` は **compound Poisson–Gamma** を評価します。個数nがPoisson(λ)、1個の応答がGamma(k,θ)で、n個の和はGamma(nk,θ)です。0個の確率exp(-λ)はpedestal中心0の点質量です。正側の密度は `A * Σ[n>=1] Poisson(n;λ) * Gamma(x;n*k,θ)`、原点0を固定して規格化A・λ・k・θの4パラメータをχ² fitします。平均はλkθ、分散はλk(k+1)θ²、ピークはfit範囲内の密度最大位置です。各binでGamma CDFを積分し、Poisson尾部を十分遠くまで含めます。

```bash
./artbl 1172 --analysis adc_signed_peaks --adc-peak-model poisson_gamma --from-events \
  --output-dir output/pedestal_sum_5_sigma1
```

出力は `diagnostics/rayrawN/adc_signed_peaks_poisson_gamma/` に図・TSV・ROOTとして保存します。pedestal成分を含まない範囲だけのfitでは、λ・k・規格化に強い相関が残ることがあります。λを独立に決まった光電子数とみなさず、誤差・共分散と範囲依存を確認してください。信号最頻値とモデル全体の平均λkθは区別します。

`--analysis adc_pair_sums` は、チャンネル間のピーク差をそろえた**同一RAYRAWエントリの和**を作ります。`Q_ch = pedestal Gaussian mean - raw N-sample ADC sum` とし、各ペアの最初のchを基準に `Q_first + (Δ_first/Δ_second)*Q_second` を計算します。Δは選んだ信号fitのpedestalからのピーク差です。既定ペアはch1・ch2とch5・ch6、既定のピークモデルは直近に試した `poisson_gamma` です。負側と0の値を保持し、両chに有効なN点和があるentryだけを加算します。物理イベントのcoincidence選別は掛けません。

```bash
# 保存済みの5点和とPoisson–Gamma fit結果から加算（decode・eventbuild・再fit不要）
./artbl 1172 --analysis adc_pair_sums --from-events \
  --output-dir output/pedestal_sum_5_sigma1

# 他の保存済みモデルでピーク合わせをする場合
./artbl 1172 --analysis adc_pair_sums --adc-peak-model gamma --from-events \
  --output-dir output/pedestal_sum_5_sigma1
```

`config/analysis.json` の `adc_pair_sums` に `peak_model`、`pairs`（順序付き `[基準ch, 相手ch]`）、`bin_width`（既定2 ADC）、`arguments` を設定できます。`pedestal_sum` または `adc_signed_peaks` と同時に指定する場合、必要なモデルのfitを先に実行します。単独指定では保存済みのfitが必要です。

出力先は `diagnostics/rayrawN/adc_pair_sums_<model>/` です。

- `adc_pair_sum_ch1_ch2.png/pdf`・`adc_pair_sum_ch5_ch6.png/pdf`：スケーリング後のペア和。`_log` と `_full_log` も保存します。通常図は分布の0.1～99.5%点に余白を付けた表示で、全域はROOTと`_full_log`に保持します。
- `adc_pair_alignment_ch1_ch2.png/pdf`・`adc_pair_alignment_ch5_ch6.png/pdf`：同じ対応済みentry集合での基準ch・補正前の相手ch・補正後の相手chの比較。
- `adc_pair_sums.tsv`：ピーク差、スケール係数、対応件数、片側のみ有効だった件数。
- `adc_pair_sums.root`：全域ヒストグラム、entry番号・両chの生和・補正値・スケーリング値・和を保存した `adc_pair_sums` tree、元入力・校正TSVの全文・定義。係数は点推定値として固定し、校正誤差は和の分布に伝播していません。

保存済みの `adc_corrections` treeをentry番号とchで結合するため、ch別の保存順序が異なっても対応を保ちます。同一entry・chの重複、非正のピーク差、参照pedestalや元ROOTの不一致はエラーにします。係数は選択したfitモデルに依存し、対応済みentryに限定した各chの実際の分布や和の最頻値が単純にピーク差の和になる保証はありません。

### Physical-event QTC Landau fits

```bash
./artbl 1172 --from-events --analysis qtc_landau --output-dir output/001172_noveto
# Optional manual bounds (ns), repeat for each HR QTC channel:
./artbl 1172 --from-events --analysis qtc_landau --output-dir output/001172_noveto \
  --qtc-fit-range 9 165 350 --qtc-fit-range 18 150 260
```

`qtc_landau` reads each mapped `qt_` PMT from the saved physical event ROOT's
`channel_map` (excluding `qt_unused`). Each event contributes once per present,
finite, nonnegative QTC hit; no additional paired-TDC, ADC, TOF, or region cut is
applied. Zero values remain in the histogram and are counted separately.
Default bins are 2 ns (`--qtc-bin-width`); histograms retain the full valid range.
Automatic fit bounds are the empirical 0.5% and 99.5% quantiles of positive QTC
values. Specify `--qtc-fit-range HR_CH MIN_NS MAX_NS` to override them.
The fit minimizes observed-error chi-square with a bin-integrated Landau,
excluding empty bins, and floats normalization, actual density MPV, and width.
The MPV includes ROOT's Landau location-to-mode shift. A converged fit does not
imply a satisfactory single-Landau description: inspect chi-square and the plot,
particularly for multiple populations. The `qtc_landau/` output contains individual
PNG/PDF fits, a combined plot, a TSV with bounds, errors, chi-square/NDF and p-values,
and ROOT histograms/curves/results with original event-build metadata. `--from-events`
preserves the saved event selection. The default `--analysis both` remains TOF and
efficiency only; `all` includes this new analysis.

For a **compound Poisson–Landau** trial fit with the same QTC selection/ranges:

```bash
./artbl 1172 --from-events --analysis qtc_landau --qtc-fit-model poisson_landau \
  --output-dir output/001172_noveto
```

Results are separate in `qtc_poisson_landau/`. The model draws N from Poisson(lambda)
and adds N independent Landau responses with actual single-response mode m and width c.
The n-fold ROOT Landau location is `n*(m+c*(0.22278298+log(n)))`, width `n*c`;
N=0 is an atom at zero. Origin is fixed at zero; normalization, lambda, m, c float.
Bounds: lambda 0.02–50, m 0–2*max(fit_max,fit_span), c 0.01*bin_width–fit_span.
This is a trial statistical model: QTC need not be linear in charge, so lambda
is not automatically a photoelectron count. `mpv_ns` is the continuous mixture's
maximum within the fit range; its uncertainty and a total Landau width are reported
as NA. Single-response parameters/errors are separate TSV columns. Compare chi-square
and fit status with the Landau result using identical bounds. A parameter at a bound
or unstable covariance does not constitute a well-constrained physical measurement.

### Peak-aligned sums for the two ends of each TOF scintillator

```bash
./artbl 1172 --from-events --analysis qtc_pair_sums --output-dir output/001172_noveto
```

Uses saved **single-Landau** `qtc_landau/qtc_landau.root` fits. A missing calibration
is generated automatically; newly built events also trigger a fresh Landau fit.
`--qtc-fit-range CH LOW HIGH` forces a fresh calibration with those fit bounds.
The four TOF pairs are resolved from the event ROOT `channel_map` by detector/PMT
name, without hardcoded HR channels. PMT1 is the reference:
`Q_sum = QTC_1 + (Landau_MPV_1 / Landau_MPV_2) * QTC_2`.
Only finite, strictly positive QTCs present for both ends in the **same physical event**
are added; a zero measurement in either end rejects that pair. There is no pedestal subtraction,
absolute value, extra TDC requirement, or additional TOF/ADC/fit-range event cut.
MCP has one PMT and is not paired. The original Landau calibration input and every
QTC histogram bin are checked against the events, and invalid/nonpositive/boundary
peak fits are rejected. `--analysis both` remains unchanged.

`qtc_pair_sums/` contains four sum and before/after alignment PNG/PDF plots,
a combined sum figure, a calibration/count TSV, and a ROOT file with
`qtc_pair_sums` rows (`event_entry`, `event_number`, channels, original QTCs,
scale, scaled partner QTC, sum), full-range histograms, and calibration provenance.
Scale factors are fixed point estimates; calibration/model uncertainties are not
propagated. The poor chi-square of the original broad Landau fits still limits
this calibration. Alignment of fitted MPVs does not imply that the observed sum
histogram peaks exactly at twice the reference MPV.

### ADC sample versus time density for saved physical events

```bash
./artbl 1172 --from-events --analysis adc_time --output-dir output/001172_noveto
# Optional waveform-relative time, or elapsed time since the first saved event:
./artbl 1172 --from-events --analysis adc_time --adc-time-axis sample --output-dir output/001172_noveto
./artbl 1172 --from-events --analysis adc_time --adc-time-axis run --output-dir output/001172_noveto
```

All mapped RAYRAW ADC channels are plotted separately as TH2 histograms. X defaults
to saved `adc_time_l0_ns` (LR ch2 relative time, ns), Y is raw ADC (1024 one-count
bins), color is the **number of samples** per bin, logarithmic. Every valid sample
of every matched waveform in the saved physics events fills one bin; ADC values
are neither pedestal-subtracted nor scaled, and no extra ADC/QTC/TOF/fit-range cut
is applied. L0-relative samples without an L0 match/finite time are counted and
skipped. L0 time inherits recorded timestamp quantization and path offsets.
`sample` uses saved `adc_sample_time_ns`, with the first sample of each channel
at zero. `run` assigns every sample of an event its event time in seconds since
the first saved physical event; it does not plot per-event ADC minima.

Default time bins are one sampling period (13.333 ns at 75 MHz) for l0/sample,
and approximately 200 bins across the data for run. Override using
`--adc-time-bin-width VALUE` (ns or seconds respectively), or select channels
with `--adc-time-channels 1,2,5,6`. Outputs are `adc_time/`, `adc_time_sample/`,
or `adc_time_run/`: per-channel and overview PNG/PDF, `adc_time.root` with full
TH2 histograms/provenance, and `adc_time.tsv` with waveform/sample counts and
ranges. All finite samples are retained, including ADC 0/1023 and time extrema.

For the **sample index × raw ADC** density, use:

```bash
./artbl 1172 --from-events --analysis adc_time --adc-time-axis index \
  --output-dir output/001172_noveto
```

ペデスタルrunなど、物理イベントを構築できないデータには、RAYRAWを直接読むモードを使えます。

```bash
# 先頭サンプルを0 nsとした波形の重ね合わせ（75 MHz）
./artbl 1173 --analysis adc_time --adc-time-source rayraw --decoded-dir output/decoded
# 同じ波形をsample indexで重ねる
./artbl 1173 --analysis adc_time --adc-time-source rayraw --adc-time-axis index --decoded-dir output/decoded
```

このモードはイベントビルドを行わず、`analysis.json` の `rayraw_streams` で選んだ各ストリームの全entryを集計します。既定の横軸は `sample`（ch内のsample index × `1000 / adc_sample_rate_mhz` ns）、`index` も指定できます。L0相対時間にはAMANEQとの照合が必要なので指定できません。ADC値は生値で、ADC時間窓カットやペデスタル補正は掛けません。出力は `output/<run>/diagnostics/rayrawN/adc_time_sample/` または `adc_time_index/` のPNG・PDF・ROOT・TSVです。`--adc-time-channels`・`--adc-time-bin-width` も使えます。ROOTとTSVに入力種別とRAYRAW entry数を記録し、物理イベント数と区別します。ADCサンプルが空のストリームは、`status=no_adc_samples` と件数をROOT・TSVに残し、PNG/PDFを省いて次へ進みます。低レベルの `build/analyze_adc_time` では `--skip-empty` を付けたときの動作です。通常の `--adc-time-source physics`（既定）は保存済み物理イベントを使います。

`adc_time_index/` contains the same PNG/PDF/ROOT/TSV outputs with a zero-based sample
index. The index is counted separately for each channel in each event, in the order
of that channel's samples in the `adc_ch`/`adc` arrays. Channels may be interleaved;
the index is not the global vector position, channel number, or `adc_coarse` value.
No time array or L0 match is needed for this axis. Default bins have width 1 and are
centered on integer indices (e.g. 0–59 for 60 samples); custom index bin widths must
be positive integers. Each sample is filled once, with raw ADC unchanged.

### ADC analysis window for minimum-centered N-sample sums

`config/analysis.json` now has `adc_sample_window_ns: [250.0,410.0]` and
`adc_sample_rate_mhz: 75.0`. This is **analysis-only**, relative to the first
sample of each original channel waveform (index times 1000/rate). Input decoded
ROOT and event ROOT keep their full waveforms. The event builder does not crop
or sum a fixed 12-sample interval.

Only samples in the inclusive 250–410 ns interval (indices 19–30 at 75 MHz) are
searched for the minimum. Select the **first** minimum in that interval, then
sum the requested odd N samples centered on it. All N neighbors must also lie
inside that interval; reject the waveform if they cannot be taken. For N=5,
use minimum±2 samples; N is still chosen with `--pedestal-points` or
`--peak-sum-points`. Minima outside the interval, even lower ones, are ignored.
The same window is applied to target and pedestal input before fitting/correction.
Set `adc_sample_window_ns: null` for the previous full-waveform search.

The shared selection applies to `pedestal_sum`, `rayraw_pulse_height` minima,
maxima and peak sums, ADC–TOF/ADC–QTC diagnostics, and ADC signals in physical
`tof` analysis. QTC/TOF timing selection, event building, raw waveform plots and
ADC-time density plots do not use this analysis window. Existing saved spectra
must be regenerated with `pedestal_sum` before fitting them; `adc_signed_peaks`
and `adc_pair_sums` then use those selected sums and calibrated pedestal.

```bash
./artbl 1172 --analysis pedestal_sum,adc_signed_peaks \
  --decoded-dir output/decoded --output-dir output/adc_peak_window_250_410ns \
  --analysis-config config/analysis_adc_window_250_410ns.json
```

This reproduces the existing RAYRAW-entry ADC distribution workflow with N=5,
pedestal run1173, and signed ADC `pedestal mean - target sum`, using the new
window for both runs. It is not an extra physics-event selection. Other raw
consumers may pass `--adc-window-start-ns 250 --adc-window-end-ns 410
--adc-sample-rate-mhz 75` directly. Output ROOT metadata records the window,
rate and selection rule. Original full-waveform event ROOT remains
`output/001172_noveto/001172/events/physics/events.root`. The earlier cropped
trial was renamed `output/adc_window_250_410ns_superseded_cropped` and is not used.

For **saved physical events** rather than all RAYRAW entries:

```bash
./artbl 1172 --from-events --analysis adc_peak_sums --adc-sum-points 5 \
  --output-dir output/001172_noveto
```

`adc_peak_sums/` contains each mapped ADC channel's raw N-point sum distribution,
a combined plot, counts and a ROOT tree with event_entry/event_number/channel/sum.
It applies the same analysis window from `--analysis-config` without changing the
input event ROOT or adding coincidence/ADC/QTC cuts. Invalid N-point edge windows
are counted and skipped. These plots are raw ADC sums; no pedestal correction or
new spectral fit is applied. N defaults to `pedestal_sum.points` in analysis config.

## run1172の固定倍率によるQTC・ADC加算

`config/analysis.json` と `config/analysis_adc_window_250_410ns.json` の
`qtc_pair_sums.fixed_scales`・`adc_pair_sums.fixed_scales` は、それぞれ同じconfigディレクトリの
`qtc_pair_scales_001172.tsv`・`adc_pair_scales_001172.tsv` を指します。
**現在の既定はrun1172の保存済み倍率を全runで固定して使う方式**です。
別runのピークフィットを加算のために実行したり、その結果で倍率を更新したりしません。
設定表は出力フォルダから独立した数値のコピーなので、run1172の解析結果を作り直しても変わりません。

| 種別 | 基準ch + 倍率 × 相手ch |
| --- | --- |
| QTC HR | ch9 + 1.6456631457462296 × ch10 |
| QTC HR | ch11 + 0.93297030324515084 × ch12 |
| QTC HR | ch13 + 1.1936600346360871 × ch14 |
| QTC HR | ch16 + 1.0097192012950342 × ch17 |
| ADC RAYRAW | ch1 + 1.295665947362294 × ch2 |
| ADC RAYRAW | ch5 + 1.2216679268777164 × ch6 |

QTC倍率はrun1172の単独Landau fit、ADC倍率は保存済みのPoisson–Gamma fitで求めたpedestalからのピーク差に基づきます。
ADCの倍率校正は250〜410 ns制限を導入する前の5点和から得た値です。現在の窓選別でもこの値を固定して使います。
ADCの点数は校正と同じ5点に制限し、異なる点数ではエラーになります。
固定するのは倍率です。ADCは解析対象の`pedestal_sum.root`に保存した参照pedestal Gaussian平均を引いて符号を反転します。
信号ピークfitは不要ですが、対象runの`pedestal_sum`は先に作成してください。

```bash
# 保存済み物理イベントからQTC加算。対象run番号に置き換える
./artbl 1172 --from-events --analysis qtc_pair_sums --output-dir output/001172_noveto

# 保存済みADC和から固定倍率で加算（入力はRAYRAW entry単位）
./artbl 1172 --from-events --analysis adc_pair_sums --output-dir output/adc_peak_window_250_410ns

# ADC和を作るところから。run1173をpedestalとして使う例
./artbl 1172 --decoded-dir output/decoded --analysis pedestal_sum,adc_pair_sums \
  --pedestal-run 1173 --pedestal-decoded-dir ../goto/output \
  --output-dir output/adc_peak_window_250_410ns
```

QTC出力は`<output-dir>/<run>/qtc_pair_sums/`、固定倍率のADC出力は
`<output-dir>/<run>/diagnostics/rayrawN/adc_pair_sums_fixed/`です。
QTCは同じ物理イベントの両端を加算し、ADCは同じRAYRAW entryのchを加算します。
ROOTに固定係数TSVの全文・参照run・適用モードを保存し、結果TSVにも適用モードと参照runを記録します。
表と図のピーク位置は倍率校正用の参照runの値です。対象runのピーク位置を示すものではありません。

`fixed_scales`の相対パスはanalysis JSONのあるディレクトリ基準です。
`null`にすると従来の対象runごとのピーク比を使います。
単体バイナリでは`--fixed-scales FILE.tsv`を指定し、不要となるfit入力の位置には`-`を渡せます。

## 検出器ごとのQTC和を使う全10組の相関

`--analysis tof_qtc,tof_adc,adc_qtc` は、従来の片側指定の図に加え、TOF4台とMCP-PMTの全10組を既定で作図します。
追加図はそれぞれの出力ディレクトリの`detector_pairs/`以下に保存します。
TOF4台はそれぞれ両端TDCの平均時刻、MCP-PMTはHR ch8の時刻を使い、TOFはstop − startです。
順序は1st40、1st50、2nd50、1st120、MCP-PMTです。
配線はイベントビルダーと共通の`src/eventbuild/DetectorMapping.h`を使います。

- `tof_qtc`：各組のstart/stopそれぞれのQTCとTOFの相関、計20図。TOFシンチのQTCはPMT1 + 固定倍率 × PMT2です。
- `tof_adc`：各組のTOFと現在指定しているADC chの相関、計10図。
- `adc_qtc`：各組のstart/stopそれぞれのQTCと現在指定しているADC chの相関、計20図。

MCP-PMTのQTCはHR ch18の1本を使い、足し算や2倍の処理はしません。
QTC和には両端のヒットが必要です。0のQTCも有効として扱います。
倍率は`config/qtc_pair_scales_001172.tsv`に保存したrun1172の値です。
各相関ROOTに倍率と参照run・計算式、TSVに両端QTCと倍率・ヒット識別情報を記録します。

ADCのch・最小値/任意和・点数・時間窓・RAYRAW照合方法は既存の指定を引き継ぎ、今回の追加ではADCの補正・両端加算を行いません。
現在の設定ではADC ch13、7点和、先頭サンプル基準250〜410nsです。
入力ROOTの読み込みは追加の一括ジョブごとに1回です。

```bash
./artbl 1172 --from-events --analysis tof_qtc,tof_adc,adc_qtc \
  --decoded-dir output/decoded --output-dir output/001172_noveto \
  --analysis-config config/analysis_adc_window_250_410ns.json
```

**これらはデコード済みROOTを独自に照合する診断解析です。** `--from-events`を付けても物理イベントROOTからの解析には切り替わりません。
既存と同じHR時刻補正と照合窓を使い、図ごとに必要な検出器のヒットだけを要求します。
物理イベント上の解析は引き続き`tof_pairs`などを使用してください。

追加図の既定設定はanalysis JSONの`detector_correlations`です。
`enabled: false`で従来の図だけに戻せます。`qtc_scales`の相対パスはJSONのディレクトリを基準に解決します。
単体バイナリでも`--detector-pairs --qtc-scales FILE.tsv`で全組を作れます。
このモードでは`--start`・`--stop`・`--qtc`を自動設定し、既存の指定は追加図に使いません。
`--no-plots`はROOT・TSVだけを保存します。

### 検出器QTC和のTOFパネルとフィット

`tof_qtc`の追加図では、参照の`tof_pairs`と同じ縦軸200bin・−10〜10 nsを既定に使います。
`detector_pairs/summaries/<start>__<stop>__qtc_tof.png/pdf`は、上段がstart検出器のQTC、下段がstop検出器のQTCです。
TOF–MCPの組はTOFが上、MCPが下になります。左列がフィット前、右列が同じ相関にbin平均とフィット曲線・結果を重ねた図です。
横軸は`corrected QTC [ns]`です。TOFは固定倍率で両端QTCを足した値、MCPは1本のQTCを使います。
QTCの軸範囲は自動なので、和になったQTCが400 nsを超えても表示できます。

フィット関数は従来と同じ`a + b / sqrt(corrected QTC - pedestal)`です。
`src/analysis/QtcTofFit.cc`をそのまま共用し、QTC binごとの平均TOFをSEMで重み付けして最小二乗フィットします。
既定ではa・b・pedestalの3パラメータをフィットします。最小統計はbinあたり5件、6点以上です。
QTC/TOFイベントカットは追加せず、縦軸の表示範囲外のTOFもTProfileに集計します。
右列はフィット曲線の重ね描きで、TOFから曲線を引いた残差分布ではありません。

`config/analysis.json`の`detector_correlations.tof_axis`・`qtc_bins`・`fit`で設定します。
`fit.range_ns`は補正QTCの単位でのフィット範囲です。描画・イベント選別のカットには使いません。
これらの指定は追加の`tof_qtc`だけに適用し、従来の片側指定やADCの図の設定を変えません。
各検出器ROOTにTProfile、fit点・関数・結果を保存し、まとめたROOTは`summaries/detector_qtc_tof.root`、係数と状態の表は`summaries/fit_results.tsv`に出力します。
`ok`以外のフィット状態やχ²/NDFも併せて確認してください。

## 保存済み物理イベントのQTC和–TOF相関

`--analysis tof_qtc_sums`はイベントROOTのみを読み、TOF4台＋MCP-PMTの全10組について、QTC和とTOFの相関を作ります。
`tof_qtc`のデコード済みROOT診断とは別の解析名・出力先です。

```bash
./artbl 1172 --from-events --analysis tof_qtc_sums --output-dir output/001172_noveto
```

入力は`<output-dir>/<run>/events/physics/events.root`です。
`--from-events`ではイベントビルド・デコード・ヒットの再照合を実行せず、保存済みのイベント採用条件とHR補正時刻をそのまま使います。
LR ch0・1必須、MCP基準・vetoなどの条件は、そのイベントROOTの`build_config`に記録された条件です。

TOFは両端の`hr_dt_ns`の平均、MCP時刻は1本で、組ごとのTOFをstop − startとします。
QTCは`hr_qtc_ns`のPMT1 + run1172固定倍率 × PMT2、MCPは1本です。
chはイベントROOT内の`channel_map`で名前から解決します。
各図には両検出器のTDCと、描く側の検出器のQTCが揃った同じ物理イベントを使います。
相手側のQTCの欠損はその図を除外する理由にせず、描く側のQTCはすべて0より大きいことを必須にします。TOFは両端、MCPは1本です。
QTC>0以外の追加QTC/TOF/ADCカットは掛けません。TOF表示範囲外のイベントもROOTとフィット用TProfileに残します。

出力は`<output-dir>/<run>/tof_qtc_sums/`です。
- `summaries/<pair>__qtc_tof.png/pdf`：上段start（TOF）、下段stop（TOFまたはMCP）。左がfit前、右が同じ図へのfit結果の重ね描き。
- `summaries/fit_results.tsv`：20図分の3パラメータfit結果・χ²/NDF・状態・件数。
- `summaries/detector_qtc_tof.root`：全図・TProfile・fit・キャンバスと入力イベントROOT・build_config。
- `<pair>/qtc_<detector>/tof_qtc.root`：各図の元データ。`events` treeは元イベントの`event_entry`・`event_number`と補正QTC・両端QTC・TOFを記録。
- `<pair>/qtc_<detector>/events.tsv`：同じイベント単位の表。
- `qtc_qtc/<pair>__qtc_qtc.png/pdf`：全10組の補正QTC対補正QTC。同一イベント内で両検出器のTDCとすべてのQTCが揃い、各QTCが正の場合のみ採用。色はイベント数（対数表示）。
- `qtc_qtc/<pair>__qtc_qtc.root`：2次元ヒストグラム`qtc_qtc`と、同じイベントの`event_entry`・`event_number`・`start_qtc_ns`・`stop_qtc_ns`・`tof_ns`を持つ`events` tree、倍率・イベントビルド条件。
- `tail_split_check/tail_split_by_other_qtc.png/pdf`：40 mmと50 mmのTOFテイル確認。上段はQ40–TOF（全件、300≤Q50<500、650≤Q50<950 ns）、下段はQ50–TOF（全件、350≤Q40<650、900≤Q40<1400 ns）。TOF表示は±1.3 ns。パネルの条件は診断用で、他の図の採用条件は変えません。
- `summary.tsv`：組ごとの元物理イベント数・TDCが揃った数・各図の採用件数・両検出器のQTCが揃った件数（`qtc_qtc_events`）。

図のフォーマット・縦軸−10〜10 ns・横軸`corrected QTC [ns]`と、`a+b/sqrt(QTC-pedestal)`のfitは診断版と共通です。
設定はanalysis JSONの`detector_correlations.tof_axis`・`qtc_bins`・`fit`を使い、倍率は`qtc_scales`（省略時は`qtc_pair_sums.fixed_scales`）から読みます。

### 物理イベントのQTC=0の除外

`tof_qtc_sums`と`qtc_pair_sums`は、加算・相関に使う各QTCが有限かつ0より大きいことを必須にします。
TOFはPMT1・PMT2のどちらかが0ならその検出器の図・加算に採用せず、MCPは1本が0なら採用しません。
その図に使わない検出器のQTC=0は、イベント全体を除外する条件にはしません。
この条件は解析時に適用し、保存済みイベントROOTを変更したり、run1172の固定倍率を再計算したりしません。
ROOTの`qtc_positive_required`と`qtc_validity_definition`、図のヘッダーに適用条件を記録します。

### LR ch0/ch1とMCPのオフセット診断

イベント条件を変える前に、保存済み物理イベントのLR ch0/ch1とHR ch8の時刻差を補正前後で比較できます。

```bash
./build/plot_mcppmt_lr_offsets \
  output/decoded/001172/run001172.root \
  output/001172_noveto/001172/events/physics/events.root \
  output/001172_noveto/001172/mcppmt_lr_offsets
```

入力は同じrunのデコード済みAMANEQと、`mcppmt_unique`のイベントROOTです。
各LRの補正量は全leading MCPヒットに対する±1000 ns内の最寄りLRから、`mean(t_MCP − t_LR)`として求めます（既存のHRオフセット推定と同じ方法）。
`mcppmt_lr_offsets.png/pdf`は元イベントの同じLRヒットを使った補正前後の分布、`mcppmt_lr_calibration.png/pdf`はcoincidence選別前のオフセット推定用分布です。
`offsets.tsv`に補正量、標準偏差、±10 ns内の件数を記録します。ROOTには全イベントの補正前後の差と入力・ビルド条件を保存します。
この診断はイベントビルド条件や設定JSONを変更せず、±10 nsでヒットを取り直すこともしません。元イベント中の両LRが±10 nsを満たす割合を示します。

### LRオフセット補正付きのイベント採用

標準設定とMCP用プリセットの`physics.coincidence_ns`は10 nsです。LR ch0・1はオフセット補正後に窓判定・最近傍選択を行います。他のHRの`hr_sync_ns`も既定10 nsです。`coincidence_span`を明示した場合は従来の生時刻の最大幅による選別を使います。
`lr_timestamp_ticks`は生時刻を維持し、新しい`lr_raw_dt_ns[0/1]`は生LR−MCP、`lr_dt_ns[0/1]`は補正後LR−MCPです。添字2は既存のL0差分で補正しません。`coincidence_span_ns`は生3chの最大幅を維持し、`coincidence_corrected_span_ns`を追加します。
`lr_sync_offsets`にch0・1別の`timestamp_shift_ns`・校正ペア数、`build_config`に`lr_offset_correction`・`lr_calibration_window_ns`と時刻の定義を保存します。既存イベントROOTは書き換わらず、新条件を使うには再ビルドが必要です。

フレームワークの`channel_diff`診断でも`analysis.json`の`channel_diff.lr_offset_correction=true`、`lr_calibration_window_ns=1000`で同じLR補正を使います。HR基準のHR−LR・RAYRAW−LRを補正し、LR基準のジョブは従来通りです。

`channel_diff`の補正済みヒストグラムは横軸を`時刻差 + offset (ns)`とし、図中の`offset`には時刻差に加える補正量を表示します。LRの生timestampに加える補正とは符号が逆です。

### baseline ADCからGaussianの予測件数を直接差し引く

```bash
./artbl 1172 --analysis adc_pedestal_subtract
```

保存済みの3ファイルを使います。σはrun1173の `diagnostics/rayraw0/adc_baseline_gaussian/adc_baseline_gaussian.root`、fitする分布はrun1172の `diagnostics/rayraw0/adc_baseline/adc_baseline.root`（選別なし）、引き算の対象は `adc_baseline/adc_baseline.root`（物理イベント選別あり）です。デコードやイベントビルドは実行しません。

**fitは選別なし分布にのみ行います。** σを固定し、Gaussianの規格化・平均をχ² fitします。**Gaussianのピーク位置（平均）の許容範囲は0〜10 ADC**です。これはfitに使う横軸範囲とは独立したパラメータ制約で、境界に達したfitは `mean_at_limit` と記録してそのまま使います。既定のfit範囲はchごとに `[-3σ, 0)`（ADC値、bin中心で判定）、空binを除いた観測誤差√Nを使います。設定JSONの `adc_pedestal_subtract.fit_range: [-60, 10]` で共通範囲、`fit_ranges: {"1": [-80, 10]}` でch別に指定できます。`pedestal_run`（既定1173）・`stream`（rayraw0）・`pedestal_root`（Gaussian校正ROOTの明示指定、nullなら同じ出力ルートのpedestal_run）も設定できます。

**fitした高さ・平均・σを変えず、倍率1で選別後の分布に重ねます。** fit範囲外にもGaussianを延長して、全通常binで `差し引き後 = max(0, 選別後のbin件数 − Gaussianのbin積分による予測件数)` を保存します。各binから実際に取り除く件数は `min(選別後の件数, Gaussian予測件数)` です。Gaussianの方が高ければそのbinは0となり、低ければその予測件数だけ引きます。選別後のfit・件数合わせ・規格化はしません。イベントROOTを削除・書換する処理ではなく、ヒストグラムの差です。under/overflowは保持します。

出力は `output/001172/adc_pedestal_subtract/` にROOT・TSV・PNG/PDF。`adc_pedestal_subtract_chN` は左から選別なしfit、選別後への重ね描き、差し引き後です。ROOTには `unselected_chN`、`selected_chN`、`pedestal_gaussian_chN`、`pedestal_template_chN`（Gaussian全体）、`pedestal_removed_chN`（実際に差し引いた件数）、`signal_subtracted_chN` と元fit結果を保存します。差し引き後の `GetEntries()` と右上のEntriesは **入力Entries − 実際に差し引いた件数の和** に更新します。件数はGaussianの予測に応じた小数を保持します。通常binのIntegralも非負です。under/overflowは変更せず、Entriesではその元の件数を維持します。TSVにも元の件数・Gaussian全体の予測件数・実際に引いた件数・残ったEntriesとIntegralを記録します。

正の値が残るbinの誤差には元のbin誤差とGaussianの規格化・平均のfit共分散を反映します。0に切り上げたbinの誤差は局所微分による近似で0とします（境界の信頼区間を意味しません）。固定σの校正誤差と、選別後データと選別なしfitの重複による相関は含めません。Gaussian由来の相関を再計算する勾配とfit共分散をROOTに保存します。

### 実測pedestalテンプレートでのbaseline ADC差し引き

```bash
./artbl 1172 --analysis adc_pedestal_template
```

run1173の `diagnostics/rayraw0/adc_baseline/adc_baseline.root` を実測形状テンプレートTとして使います。Gaussian fitやそのσは参照せず、横方向の移動・平滑化・rebinも行いません。run1172の選別なし `diagnostics/rayraw0/adc_baseline/adc_baseline.root` のpedestal領域で、**倍率Aだけ**をχ² fitします。選別後分布は倍率決定に使いません。

既定のfit範囲はテンプレートの下側0.5%分位点を含むbinの下端〜0 ADC（上端を含まないbin中心判定）です。`config/analysis.json` の `adc_pedestal_template.fit_range: [-60, 0]` で共通、`fit_ranges: {"1": [-70, 0]}` でch別の範囲を指定できます。`pedestal_run`（1173）・`stream`（rayraw0）・`pedestal_root`（nullなら同じ出力ルートのpedestal runのbaseline ROOT）で参照先を変えられます。

χ²は、データのPoisson分散を期待件数A×Tで評価し、テンプレート自身の統計誤差も加えた `Σ(D−A×T)² / (A×T+A²×Var(T))` です。D=0でもT>0のbinを使います。D=T=0は除外し、T=0かつD>0のbinは `D²/Var(D)` の倍率に依存しない項として含めます。1パラメータのMinuit2 fitでAとHessian誤差を求めます。χ²/NDFは形状の一致を判断するため図と表に残します。

全通常binで、求めたA×Tをそのまま選別後の分布へ移し、`残り=max(0,選別後−A×T)`、`実際の除去=min(選別後,A×T)` とします。残りのEntriesは元のEntriesから実際の除去件数の総和だけ減らします。under/overflowは保持し、イベントROOTは変更しません。

出力は **`output/001172/adc_pedestal_template/`** です。Gaussian版の `adc_pedestal_subtract/` は保持します。`adc_pedestal_template_chN.png/pdf` は左から選別なしとテンプレート、選別後への重ね描き、差し引き後です。右上にEntries・StdDev、選別なしの図には倍率・fit範囲・χ²/NDFも表示します。4chまとめのPNG/PDF、ROOT、TSVも作ります。ROOTには `pedestal_reference_chN`（元の実測bin）、`pedestal_template_chN`（A×T）、`unselected_chN`、`selected_chN`、`pedestal_removed_chN`、`signal_subtracted_chN` と倍率・誤差・χ²/NDF・入力パスを保存します。

表のピーク位置は−20〜20 ADCの5bin移動和による診断値で、位置を合わせる処理ではありません。テンプレートの形状差は倍率だけでは解消しないので、左の重ね描きとχ²/NDFで確認します。表示するbin誤差は倍率誤差と元テンプレートの統計誤差を加えた近似で、倍率とテンプレートbin間の共分散、および選別なしデータとの重複による相関は含めません。0に切り上げたbinの誤差は局所微分近似で0とし、境界の信頼区間ではありません。

### adc_signed_peaksの固定ペデスタルROOT

`config/analysis.json`の`adc_signed_peaks.pedestal_roots`で、RAYRAW番号別の固定校正ROOTを指定できます。標準設定のrayraw0は`output/pedestal_sum_5/001173/diagnostics/rayraw0/pedestal_sum/pedestal_sum.root`を参照します。

```bash
./artbl 1172 --analysis adc_signed_peaks
```

指定ROOTのGaussian mean・sigma・誤差を再フィットせずに使います。ADC分布は指定run自身のデコード済みRAYRAWから作り、`x = 固定ペデスタルGaussian mean − 対象runのN点ADC和`で変換します。sigmaの差し引き・絶対値は使いません。
`pedestal_sum.points`は固定ROOTの`sum_points`と一致する必要があります。対象波形の時間窓は現在の`adc_sample_window_ns`を使います。古い固定ROOTに時間窓がない場合も、その校正値をそのまま使い、固定ROOTの選別条件と対象の選別条件を別々に記録します。
単独実行では既存のデコード済みROOTを使い、未生成ならデコードします。対象runの`pedestal_sum.root`を事前に作る必要はありません。出力先は従来通り`output/<run>/diagnostics/rayraw0/adc_signed_peaks/`です。
ROOTの`pedestal_reference_root`・`pedestal_run`・`target_input`・`target_run`・`adc_sample_selection`に参照元を記録します。`pedestal_roots`を空のオブジェクトにすると、従来の保存済み`pedestal_sum.root`の再フィットに戻ります。この設定はデコード済み波形の診断解析に適用し、物理イベントの採用条件は変更しません。


ADC baselineの2ch加算とpedestal差し引きは `adc_baseline_pair_sums` で実行します。

```bash
./artbl 1172 --analysis adc_baseline_pair_sums
# AC専用の設定を選ぶ場合
./artbl 1172 --analysis adc_baseline_pair_sums --analysis-config config/analysis_ac_baseline.json
```

既定は `config/analysis.json` の `adc_baseline_pair_sums` を参照します。`--analysis-config` 指定時はそのJSONに切り替わります。`src/driver/Configuration.cc` が値を検証し、`src/driver/Execute.cc` の `baselinePairSums` が `build/analyze_adc_baseline_pairs` を呼び出します。計算本体は `src/analysis/AnalyzeAdcBaselinePairs.cc`、Poisson-Gamma関数と規格化χ² fitは従来と同じ `src/analysis/AdcPeakFit.h` を使います。

`pedestal_run: 1173`、`scale_run: 1172`、`stream: "rayraw0"` が既定です。入力は次の4つで、波形のdecodeやevent buildは実行しません。

- Pとpedestal加算分布：`output/001173/diagnostics/rayraw0/adc_baseline/adc_baseline.root`
- Sと固定倍率Cの校正：`output/001172/adc_baseline/adc_baseline.root`
- 解析対象runの選別あり：`output/<RUN>/adc_baseline/adc_baseline.root`
- αの規格化に使う選別なし：`output/<RUN>/diagnostics/rayraw0/adc_baseline/adc_baseline.root`

JSONの `pedestal_root`・`calibration_root`・`beam_root`・`unselected_root` がnullの場合は上記を組み立てます。個別のROOTを指定した場合はそちらを読みます。相対パスはJSONのあるディレクトリを基準に解決します。sample数・周波数・各chのsample index窓が入力間で一致しない場合はエラーにします。窓を変えた際は、ビーム選別あり・選別なし・pedestalの `adc_baseline` を同じ `adc_baseline.windows_samples` で再作成してください。今回のch6は18〜29です。

各chのQは現在のbaseline差分（先頭5点和−指定窓の最小値中心5点和）です。Pはpedestal runの保存済みヒストグラムで最大binの中心とします（同率なら最初のbin）。Gaussian fitは行いません。総数1にしたpedestalのコピーも診断用に保存しますが、peak位置やH_pedのイベント数は変えません。

校正runの `Q-P` をPoisson-Gammaでfitし、範囲内の密度の最頻値δを数値的に取得します。`S=P+δ`、`C=(S1-P1)/(S2-P2)=δ1/δ2` です。平均やPoisson λをpeakとして使うことはありません。fit関数の原点は0で、規格化N・λ・Gamma形状k・scale θの4パラメータをfitします。`signal_fit_range: [50,600]` はQ-P軸の範囲で、`signal_fit_ranges: {"1": [80,500]}` のようにch別に上書きできます。最小化が成立しない場合や最頻値がfit境界にある場合は結果を公開せず停止します。ROOT status 1・covariance status 2（正定値行列への補正）でも有効な最小値に達した場合は、誤差を伝播しないpeakの点推定として使用し、`covariance_forced_positive` と終了状態を表に明記します。その他の失敗は計算回数・strategyを増やして一度再試行します。境界に達したfitパラメータがある場合は `calibration.tsv` のfit_statusに記録します。

`pairs: [[1,2],[5,6]]` の両chの値を、`adc_baseline_values` の同一 `source_entry` ごとに合わせ、`(Q1-P1)+C*(Q2-P2)` をFillします。片側しかないentryは加算しません。ビームの選別あり・選別なし・pedestalすべてに同じP・Cと共通binを使います。`bin_width` は加算ADCのbin幅です。別runでも `scale_run: 1172` のままなら倍率は1172を基準に再現します。

αは選別なしの加算ヒストグラムだけを用いて、`H_unselected` に `α H_ped` を合わせる1パラメータのPearson χ² fitで求めます。pedestal有限統計を含む分母 `α T + α² Var(T)` を用います。`normalization_fit_range` がnullの場合は加算pedestal分布の下側0.5%分位点のbin下端から0未満までです。手動では `normalization_fit_range: [-80,0]`、ペア別には `normalization_fit_ranges: {"1,2": [-60,0], "5,6": [-80,0]}` と指定します。αを選別あり分布に合わせ直す処理はありません。

出力は `output/<RUN>/adc_baseline_pair_sums/` です。ペアごとの `adc_baseline_pair_sum_ch1_ch2.png/pdf`・`adc_baseline_pair_sum_ch5_ch6.png/pdf` に、左から選別なし分布でのα規格化（normalization図）、選別ありビームと規格化pedestalの重ね描き、負binを0にした差分を並べます。符号付き差分のパネルは出力しません。`normalization_chN_chM.png/pdf` は選別なし分布でのα fit、`calibration_chN.png/pdf` はpedestalと信号peak fitです。

`adc_baseline_pair_sums.root` の `H_beam_chN_chM`・`H_ped_chN_chM`・`H_unselected_chN_chM`・`alpha_H_ped_chN_chM`・`H_signal_chN_chM`・`H_signal_clipped_chN_chM` に全binを保存します。`H_signal=H_beam−αH_ped` は負binも保持し、そのEntriesは符号付きの正味件数です。`H_signal_clipped` は以前の表示方法に合わせた0止めの分布で、Entriesは実際に差し引いた分を元の件数から引きます。元イベントを削除する処理ではありません。

`calibration.tsv` にP・S・δとfit情報、`adc_baseline_pair_sums.tsv` にC・α・規格化範囲・χ²/NDF・有効ペア数と差し引き件数を保存します。ROOTの `adc_baseline_pair_values` treeは各Fillの入力種別（0=選別あり、1=pedestal、2=選別なし）・元entry・物理event番号・Q1・Q2・Q_sumを保持します。CとPの推定誤差は加算binへ伝播せず、差分bin誤差にはビーム統計・pedestal有限統計・α誤差を含めます。αとテンプレートbinの相関、選別ありとなしの重複の相関は含まない近似です。


`adc_baseline_pair_sums` は、各ペアの基準ch・相手chのスケーリング前・相手chのスケーリング後を重ねた `adc_pair_alignment_ch1_ch2.png/pdf` と `adc_pair_alignment_ch5_ch6.png/pdf` も出力します。青は `Q1-P1`（ch1またはch5、倍率1）、灰色の破線は `Q2-P2`（ch2またはch6、補正前）、赤は `C*(Q2-P2)` です。加算分布H_beamに使った同一の物理イベントのペアだけを使い、3分布とも同じ件数・共通bin幅でFillします。縦軸の規格化やpedestalイベントの差し引きは行いません。標準のJSON参照・倍率Cの決め方は `adc_baseline_pair_sums` と共通です。

追加のROOTは `adc_pair_alignment.root` で、`reference_chN_chM`、`partner_before_chN_chM`、`partner_scaled_chN_chM` とP・C・ペア件数・元結果ROOTのパスを保存します。実装は `AnalyzeAdcBaselinePairs.cc` の `exportPairAlignment` です。

保存済みの `adc_baseline_pair_sums.root` がある場合は、fitをやり直さず次でも出力できます（ROOT環境を読み込んだ状態）。このモードはJSONを読まず、保存済みROOTの `adc_baseline_pair_values` の物理イベント行（input_kind=0）と保存されたP・C、H_beamのbin幅を使います。

```bash
./build/analyze_adc_baseline_pairs --alignment-only \
  output/001172/adc_baseline_pair_sums/adc_baseline_pair_sums.root \
  output/001172/adc_baseline_pair_sums
```


## 全解析共通のヒストグラム出力引数

`./artbl RUN ...` と `./build/analyze_*` / `./build/plot_*` などのC++解析コマンドに、次の引数を追加できます。

| 引数 | 用途 |
|---|---|
| `--hist-x-range MIN MAX` | 横軸の表示範囲。値は各図の横軸の単位 |
| `--hist-bin-width WIDTH` | 出力ヒストグラムの横軸bin幅 |
| `--hist-y-range MIN MAX` | 縦軸の表示範囲 |
| `--hist-y-bin-width WIDTH` | 2次元ヒストグラムの縦軸bin幅 |
| `--hist-match 'GLOB'` | ヒストグラム名または画像ファイルのパスに一致する図だけへ適用 |

例：イベント選別なしのrun1172のADC baseline分布を横軸−100〜800 ADC、bin幅5 ADCで出力します。出力先の名前は選別の有無を変更しないため、`--adc-baseline-source rayraw` を指定してください。

```bash
./artbl 1172 --analysis adc_baseline \
  --adc-baseline-source rayraw --decoded-dir output/decoded \
  --output-dir output/001172/noselect \
  --hist-x-range -100 800 --hist-bin-width 5
```

選別した保存済み物理イベントに対する解析は `--from-events` を指定し、`--adc-baseline-source rayraw` を外します。複数解析で単位が混在する場合は、たとえば `--hist-match '*adc_baseline*'` で対象を限定してください。JSON側では `--analysis-config`（既定 `config/analysis.json`）のトップレベルで次の設定を指定できます。省略したキーとnullは従来どおりです。CLIは該当キーだけJSONを上書きし、有効な設定は各runのログの `analysis_configuration.json` に保存されます。

```json
"histogram_output": {
  "x_range": [-100, 800],
  "bin_width": 5,
  "y_range": null,
  "y_bin_width": null,
  "match": "*adc_baseline*"
}
```

通常変更するのは出力画像と、画像に対応して追加する `画像名.hist.root` です。元の解析ROOT・fit結果・イベント選別・校正倍率を保持し、1次元の件数fit曲線は出力bin幅の比を掛けて重ねます。ただし `adc_baseline_pair_sums` の `--hist-match` なしのbin幅指定は、ペア和の生成時にも適用します。JSONの `adc_baseline_pair_sums.bin_width` より共通の幅指定を優先し、元のイベント値からペア和・pedestalを再Fillし、その幅でαを再fitします。幅5から2への変更も可能です。校正P・Cは、後述の `fixed_calibration_root` を指定すれば保存値をそのまま使います。横軸範囲は表示範囲であり、イベントカットではありません。全イベントのEntries・StdDevを維持し、範囲外もROOTに保持します。`--no-plots` の解析では図と追加ROOTを生成しません。`artbl map` でも共通引数を指定できますが、マップは検出位置の図なのでbin幅で位置を結合しません。

出力ROOTの `canvas` に表示した図、`histograms/`（分割図は `pad_N/` 以下）に表示用ヒストグラム、`histogram_output_arguments` に適用引数を保存します。複数ページPDFではROOTのキーcycleに各ページを保存します。同じstemのPNG/PDFも同じROOTへ保存します。

再bin化は、既存binを丸ごと加算し、誤差の二乗和を取り、underflow/overflowも保持します。したがって指定幅は**元のbin幅以上の整数倍**が必要です。割り切れない最後のグループはゼロ埋めで同じ幅に拡張します。幅を小さくする指定・非整数倍・可変幅binは、元のイベント座標なしには正確に再分配できないため明示的なエラーになります。必要な場合は従来の解析固有のbin設定（例：`--adc-time-bin-width`、`--qtc-bin-width`）で解析用bin幅を先に指定してください。チャンネル別効率などのラベル付きbinは結合しません。時系列rateは平均、1次元TProfileはROOTの重み付きpoolingでまとめます（profileのbin数はまとめる数で割り切れる必要があります）。

実装：`HistogramOptions.h` / `HistogramMain.cc` が全C++解析の共通引数を処理し、`HistogramOutput.h` と `saveHistogramCanvas` が出力時の再bin化・範囲指定・ROOT保存を行います。`src/driver/Arguments.cc` / `Configuration.cc` / `Execute.cc` がCLI・JSONの優先順位を検証し、各子コマンドへ渡します。


スケーリング前後の3分布は元イベントのQ1/Q2を保存しているため、`--alignment-only` では元の幅2に対して幅5なども**イベント値から正確に再Fill**できます。P・C・fit結果は変更しません。この場合は `adc_pair_alignment.root` 自体にも指定したbin幅の3分布を保存します。

```bash
./build/analyze_adc_baseline_pairs --alignment-only \
  output/001172/adc_baseline_pair_sums/adc_baseline_pair_sums.root \
  output/001172/adc_baseline_pair_sums/bin5 \
  --hist-x-range -100 800 --hist-bin-width 5
```


## 固定pedestal・固定ADCスケールによるAC効率スキャン

1052〜1172のGoogle Sheets位置表を使う解析設定は `config/analysis_adc_pair_efficiency_scan.json`、対象位置表は `config/efficiency_scan_1052_1172.tsv` です。実際のバッチジョブは `output/adc_pair_efficiency_scan_1052_1172/config/` にコピーした設定と、`runtime/build/` に固定コピーしたC++実行ファイルを使います。クイック解析の `../goto` は入力データの読み取りだけに使います。

処理は次の順です。

1. デコード済み `../goto/output/<RUN>/run<RUN>.root` と `rayraw0_run<RUN>.tree.root` から物理イベントを新規構成します。MCP-PMT HR ch8を時刻順に採用し、時刻オフセット補正後±10ns以内のLR ch0/ch1を両方必須とし、ヒットを再利用せず、採用したMCPから100ns以内のMCPを除外します。
2. 物理イベントと選別なしRAYRAWの両方でADC baseline分布を作ります。各chの先頭5点和から最小値中心5点和を引き、探索窓はch1=18〜28、ch2=19〜29、ch5=22〜32、ch6=18〜29（0始まり・両端含む）です。信号側5点はすべて窓内にあることが必須です。
3. `adc_baseline_pair_sums.fixed_calibration_root` で指定した保存済みrun1172のペア解析ROOTから、P・信号peak・δ・CとPoisson-Gamma fit結果を読み取ります。fitを再実行しません。保存参照とpedestal run1173のsample窓・点数・rate・P・ch別形状が一致することを検証します。
4. ch1/ch2とch5/ch6について `(Q1-P1)+C*(Q2-P2)` を同一イベント内で作ります。bin幅は2 ADCです。run1173の同じ波形値・同じP/Cから作るpedestal形状を全runで固定し、αだけを各runの選別なし分布でfitします。既定の規格化窓はpedestal下位0.5%のbin端〜0未満です。
5. `max(0, H_beam-alpha*H_ped)` の全binを加えた残存件数（`H_signal_clipped.GetEntries()`）を分子とします。分母は **LR ch0/ch1/MCPのコインシデンスで採用された物理イベント総数** です。RAYRAW未照合・ADC窓外・片側ADC無効のイベントも分母から引きません。ROOTの `physics_events` と物理events treeの件数を突き合わせます。
6. `adc_baseline_pair_sums/efficiency.tsv` に小数の残存Entriesをそのまま書き、マップ生成時も整数へ変換しません。同じ位置のrun1077・1170は、分子と分母をそれぞれ合算してから比を取ります。AC 1stはch1+ch2、AC 2ndはch5+ch6の2枚です。

参照データは `output/adc_pair_efficiency_scan_1052_1172/reference/` にコピーし、SHA256と元パスを記録します。P/Cは固定係数として扱います。`artbl map --stat-errors` を付けると、保存済みのペアROOTから線形近似の統計誤差を計算できます（境界での信頼区間ではありません）。各runのα・fit範囲・χ²/NDFと差し引き件数は従来どおりペア解析のTSV/ROOTに保持します。

`adc_baseline.plots` と `adc_baseline_pair_sums.plots` はtrue/false（省略true）です。スキャン設定はfalseにして各runのROOT/TSVのみを保存し、最後に2枚のマップをPNG/PDF/ROOTで出力します。

再実行の例：

```bash
# index=1はrun1052。run番号との対応はconfig/runs.list。
bash scripts/run_adc_pair_efficiency_scan.sh \
  output/adc_pair_efficiency_scan_1052_1172 1

# 未完了runだけをLSFに再投入し、終了後に監査・マップ生成。
bash scripts/submit_adc_pair_efficiency_scan.sh \
  output/adc_pair_efficiency_scan_1052_1172

# 全run終了後の監査とマップ生成だけを実行。
bash scripts/finish_adc_pair_efficiency_scan.sh \
  output/adc_pair_efficiency_scan_1052_1172
```

監査ツール `audit_adc_pair_efficiency_scan` は、固定参照のP/C・Poisson-Gamma全パラメータ・ch別pedestal形状・元pedestalイベントから復元したペア形状、イベント構成条件、分母、各binの差し引きと残存Entries、マップTSVの小数精度を全runで検証します。未完了中は `--available` で完了分だけを監査できます。最終 `audit/run_results.tsv` は各runの座標・物理イベント総数・有効ADCペア数・差し引き後Entries・効率・αを保存します。

位置表についてはSheetsのconditionに書かれたmm座標を優先し、commentのステージ値を `x=(stage_x-70100)/10`、`y=(90.5-stage_y)*10` で照合しています。対象115runのうち92runは両方が一致、22runはconditionのみ、run1108はcondition空欄のためcommentから(5,-5)mmと確認しました。condition/comment間の位置矛盾はありません。旧TSVのrun1145〜1152の8件はSheetsに合わせて修正しました。1068・1069・1083・1114・1125・1158はjunk/非解析用として除外しています。詳細と元のSheetsスナップショットは `audit/position_audit.tsv`、`position_changes.tsv`、`excluded_runs.tsv`、`runlist_google_snapshot.json` に保存しています。


### AC効率マップの統計誤差・固定軸範囲

```bash
scan=output/adc_pair_efficiency_scan_1052_1172
./artbl map config/efficiency_scan_ac60_edges.tsv \
  --input-dir "$scan" --efficiency-subdir adc_baseline_pair_sums \
  --output-dir "$scan/map_ac60_edges_stat" --series ac:1 --series ac:2 \
  --stat-errors --hist-x-range -4 4 --hist-y-range -4 4
```

位置TSVは内側36地点と半分がACに重なる辺上24地点を選びます。辺上は一方の座標が±30mm、他方が−25/−15/−5/5/15/25mmです。`map` はJSONを読みません。既存の各runの `efficiency.tsv` と `adc_baseline_pair_sums.root` を読み、再イベントビルド・再fitせずに描きます。

`--stat-errors` はAC1/AC2のペア効率に対応し、ROOTがない場合はエラーにします。図は各地点に効率と±1σを2段表示します。`statistical_errors.tsv` の誤差はパーセントポイント単位です。`efficiency_map.root` には同名の `TGraph2DErrors`（X/Yはmm、ZとZ誤差は%）、表示範囲の `TParameter<double>`、誤差定義を保存します。従来の `efficiency_map.tsv` の列・分子・分母・効率は変えません。

誤差計算は `src/analysis/diagnostics/EfficiencyMapStatistics.h`、描画は `PlotEfficiencyMap.cc`、CLI転送は `src/driver/Main.cc` です。正の残差を持つbin集合をA、全物理イベント数をN、差し引き後の分子をS、p=S/Nとします。A内のビーム件数合計をB、pedestal件数をTとすると、1runで

```text
V_ped   = alpha^2 * T
V_alpha = T^2 * sigma_alpha^2
sigma_eff [%] = 100/N * sqrt(B*(1-p)^2 + (N-B)*p^2 + V_ped + V_alpha)
```

を使います。選別件数と分母の相関を含み、差し引きがなければ二項誤差に戻ります。αは全bin共通のため、規格化誤差はbinごとの誤差二乗和ではなく、Tを合計してから伝播します。同じ座標の複数runはB/N/Sを合算し、共通pedestalの各binについて `(sum_run alpha_run * I_active)^2 * Var(T_bin)` を使って共有相関を残します。αの誤差はrun間で独立として加えます。

これは正の残差binを固定した局所的な線形近似です。P/Cの推定誤差、αとtemplateの相関、選別あり/なし標本の重複がαに与える相関、αのrun間相関は含めません。ゼロにclipしたbinの境界信頼区間ではありません。定義は図と同じフォルダの `statistical_error_definition.txt` にも保存します。

軸範囲の単位は図と同じcmです。`--hist-x-range` と `--hist-y-range` を両方指定した場合、余白調整で範囲を拡張せず、縦横の距離尺度が一致するcanvas比率を使います。


### ACスキャン各runの保存結果から図だけを出力

```bash
scan=output/adc_pair_efficiency_scan_1052_1172
run=001052
env LD_LIBRARY_PATH=/sw/packages/root/6.32.04/lib \
  ./build/analyze_adc_baseline_pairs --plots-only \
  "$scan/$run/adc_baseline_pair_sums/adc_baseline_pair_sums.root" \
  "$scan/$run/adc_baseline_pair_sums"

# 115runの未完了分をLSFへ投入（同スキャンのplotting/runtimeを使用）。
bash scripts/submit_adc_pair_scan_plots.sh "$scan"
```

`--plots-only` は `src/analysis/AnalyzeAdcBaselinePairs.cc` の `renderSavedPlots()` から、通常解析と共通の `renderPlots()` を呼びます。保存されたヒストグラム・Poisson-Gamma関数/fit結果・規格化モデル・同一イベントのADC値をそのまま描き、fitや件数計算は行いません。JSONを読みません。既存の主結果ROOT・alignment ROOT・各TSVは変更せず、図だけを追加します。元の解析設定はスキャン内の `config/framework.json` と `config/analysis.json` に記録されています。

各runに10種類のPNGとPDFを出力します：`adc_baseline_pair_sum_ch1_ch2/ch5_ch6`（選別なし＋規格化pedestal、選別あり＋同じpedestal、負binを0にした差分）、`normalization_ch1_ch2/ch5_ch6`、`adc_pair_alignment_ch1_ch2/ch5_ch6`、`calibration_ch1/ch2/ch5/ch6`。pairヒストグラムは効率マップと同じ保存済み2 ADC/binです。`calibration_ch*` は固定したpedestal run1173と信号校正run1172の図なので全runで共通です。

LSFの実行スクリプトは `scripts/plot_adc_pair_efficiency_scan.sh`、投入は `submit_adc_pair_scan_plots.sh`、完了検証は `finish_adc_pair_scan_plots.sh` です。実際にはスキャン内の `plotting/runtime/` に固定した実行ファイルとスクリプトを使います。各runのROOT/TSVのSHA256を描画前後で比較し、PNG/PDFの全20ファイルを検査します。進捗は `plotting/status/`、ログは `plotting/logs/`、最終結果一覧は `plotting/plot_results.tsv`、全完了マーカーは `plotting/all.done` です。

### AC efficiency from a fixed pedestal quantile (no normalization fit)

`adc_threshold_efficiency` uses the saved run1172 Poisson-Gamma calibration **only as fixed P/C values** and the same-entry pedestal1173 charges saved in that reference. It does not run a fit, normalize a template to a beam distribution, or subtract pedestal counts.

For each pair (ch1/ch2 and ch5/ch6), form `Qsum=(Q1-P1)+C*(Q2-P2)` for the pedestal entries. On a zero-anchored histogram with width `pedestal_bin_width`, choose the **upper edge of the first bin whose cumulative count reaches 99.865% of all pedestal pairs**, including negative charges. This is the one-sided Gaussian +3σ probability, without assuming a Gaussian shape. A beam pair is signal exactly when `Qsum > threshold` (equality is excluded). The efficiency denominator is **all saved physical coincidence events**, even when ADC is missing or a minimum cannot satisfy the sample window.

The dedicated settings file is `config/analysis_adc_threshold.json`, section `adc_threshold_efficiency`:

- `reference_root`: frozen pair reference containing P/C and `input_kind=1` pedestal values. The current reference is `output/adc_pair_efficiency_scan_1052_1172/reference/calibration_pairs_1172.root` (P from1173, C from1172).
- `beam_root`: optional saved **selected** `adc_baseline.root`; default `<output>/<run>/adc_baseline/adc_baseline.root`.
- `quantile`: `0.99865`; `pedestal_bin_width`: `2` ADC. Both determine the fixed threshold.
- `bin_width`: display spectrum width; `--hist-bin-width` overrides this without changing the threshold. `plots`: write PNG/PDF.

Use the already rebuilt physical sample in the scan directory:

```bash
./artbl 1172 --analysis adc_threshold_efficiency \
  --analysis-config config/analysis_adc_threshold.json \
  --config output/adc_pair_efficiency_scan_1052_1172/config/framework.json \
  --output-dir output/adc_pair_efficiency_scan_1052_1172
```

This command reads saved per-event baseline values; it does not decode or build events. For a new run, first produce the selected baseline with `--analysis adc_baseline` using the desired framework configuration and the same output directory. ADC minimum windows are controlled by `adc_baseline.windows_samples`, and all five samples must be inside each window. The threshold analysis verifies that sample windows, point count and sample rate agree with the fixed reference.

Outputs are `<output>/<run>/adc_threshold_efficiency/{adc_threshold_efficiency.root,thresholds.tsv,efficiency.tsv,adc_threshold_ch1_ch2.{png,pdf},adc_threshold_ch5_ch6.{png,pdf}}`. Each ch pair is now written in both logarithmic y (existing `adc_threshold_chN_chM`) and linear y (`adc_threshold_chN_chM_linear`) PNG/PDF files. Both use the identical bins and threshold; linear y starts at zero. The ROOT file includes the pedestal histogram used to find the threshold, raw beam/signal histograms, strict-threshold audit rows and counts. It preserves the original pair-sum results.

For1052–1172, `output/adc_pair_efficiency_scan_1052_1172/threshold_method/` holds pinned binaries/configuration, the115-run list, job logs, and combined results. `scripts/submit_adc_threshold_scan.sh SCAN_DIR` submits missing runs (queue a, four concurrent jobs); `scripts/finish_adc_threshold_scan.sh SCAN_DIR` validates outputs and builds `maps_all` plus `maps_ac60_edges`. Maps retain the same position selections and axes−4..4cm. A direct map command is:

```bash
./artbl map config/efficiency_scan_ac60_edges.tsv \
  --input-dir output/adc_pair_efficiency_scan_1052_1172 \
  --efficiency-subdir adc_threshold_efficiency --series ac:1 --series ac:2 \
  --stat-errors --hist-x-range -4 4 --hist-y-range -4 4 \
  --output-dir output/adc_pair_efficiency_scan_1052_1172/threshold_method/maps_ac60_edges
```

Statistical errors are `100*sqrt(eff*(1-eff)/N)` percent, conditional on the fixed threshold and P/C; uncertainty in the finite-statistics pedestal quantile/calibration is not included. Repeated positions combine the integer signal counts and physical-event denominators before computing efficiency/error. Implementation: `src/analysis/AnalyzeAdcThresholdEfficiency.cc`; configuration/CLI routing: `src/driver/{Configuration,Execute}.cc`; map error handling: `src/analysis/diagnostics/{EfficiencyMapStatistics.h,PlotEfficiencyMap.cc}`.

Saved threshold results can be replotted without any JSON, event processing, or changes to the scientific ROOT/TSV files:

```bash
./build/analyze_adc_threshold_efficiency --plots-only \
  output/adc_pair_efficiency_scan_1052_1172/001172/adc_threshold_efficiency/adc_threshold_efficiency.root \
  output/adc_pair_efficiency_scan_1052_1172/001172/adc_threshold_efficiency
```

The normal `./artbl ... --analysis adc_threshold_efficiency` command still uses the same `analysis_adc_threshold.json` settings and now exports both y-axis versions whenever `plots` is true.

To regenerate both y-axis versions for all completed115 scan runs, use:

```bash
bash scripts/replot_adc_threshold_scan.sh output/adc_pair_efficiency_scan_1052_1172 4
```

This reads the saved per-run ROOT files with `--plots-only`, checks ROOT/TSV hashes before and after, and records status/logs under `threshold_method/linear_plots/`. No JSON is read in this rendering mode. Rendering both scales is implemented in `renderPlots` in `src/analysis/AnalyzeAdcThresholdEfficiency.cc`.

### Raw drift-chamber X/Y correlations without physical-event selection

`build/plot_drift_chamber_xy` reads decoded RAYRAW1/2 `tree` directly. It uses `config/drift_chambers.json` for chamber/plane channels, `tdc.nominal_tick_ns`, `tdc.count_modulus`, and `raw_xy_plot.bins` (default512 per axis; override `--bins N`). Current mapping is X=ch25/Y=ch13 in both streams, upstream=rayraw1 and downstream=rayraw2.

```bash
source /sw/packages/root/6.32.04/bin/thisroot.sh
./build/plot_drift_chamber_xy config/drift_chambers.json \
  ../goto/output/001172/rayraw1_run001172.tree.root \
  ../goto/output/001172/rayraw2_run001172.tree.root \
  output/001172/diagnostics/drift_chamber_xy
```

This is a standalone diagnostic executable, not an `./artbl --analysis` selection. It reads no `analysis.json`/`framework.json`, does not build/read physics events, and does not apply LR/MCP coincidence or veto conditions. All original records and overflow flags are retained. Each record contributes all Cartesian combinations of its X and Y **leading** hits. Empty-plane records contribute zero hit pairs; they remain in the per-record audit and total-record count. No cross-stream joining is needed for separate chamber maps.

The shared firmware IP settings specify75MHz coarse time with4-bit fine count: nominal `1 TDC count = 1000/75/16 = 0.833333... ns`. This is a nominal encoded tick, not a measured timing resolution; identity of the deployed bitstream is unverified. The 15-bit TDC wraps at32768 counts (about27.307microseconds). These plots keep the encoded count with no modulo unwrapping or T0 correction. The ns axis is simply `raw_count * nominal_tick_ns`, not a calibrated absolute hit time or drift distance. Each default histogram bin spans64counts=53.333ns; this plotting bin width differs from the underlying TDC tick.

Outputs: `drift_chamber_xy.root`, `summary.tsv`, and `{upstream,downstream}_xy_tdc_{counts,ns}{,_logz}.{png,pdf}`. The unsuffixed plots have linear color scale and `_logz` uses logarithmic color scale. ROOT stores unweighted pair histograms, the complete configuration, source paths, and per-record X/Y multiplicities/overflow/pair counts. Legend Events=records with hits in both planes; Entries=hit-pair count. With multiple hits, these correlations include all possible X/Y combinations and are not reconstructed track maps. T0 and coordinate signs remain unset. Implementation: `src/analysis/diagnostics/PlotDriftChamberXY.cc`.

For a display-only zoom of the nominal ns axes (0–11000ns) while retaining the full histograms and counts:

```bash
./build/plot_drift_chamber_xy config/drift_chambers.json \
  ../goto/output/001172/rayraw1_run001172.tree.root \
  ../goto/output/001172/rayraw2_run001172.tree.root \
  output/001172/diagnostics/drift_chamber_xy/zoom \
  --hist-x-range 0 11000 --hist-y-range 0 11000 --hist-match '*_ns*'
```

The shared output helper `src/analysis/common/HistogramOutput.h` now obtains X bin width through `GetXaxis()->GetBinWidth(1)` so display-range changes also work on TH2 without the invalid `TH2::GetBinWidth` warnings. Histogram contents and fit-scaling rules are unchanged.

### Jet stamp versus MCP-PMT timing diagnostic

`build/plot_jet_mcppmt_timing` compares unwrapped RAYRAW1/2 record timestamps with all AMANEQ HR ch8 leading timestamps. It reads `config/drift_chambers.json`, section `timestamp_diagnostic` (MCP channel, broad search half-width50000ns, dt bin width100ns, peak-core half-width2048ns, display half-width10000ns, local-TDC diagnostic residual display half-width3000ns). The existing `tdc` and `planes` sections define the local TDC unit and ch mapping. It does not read `analysis.json`/`framework.json` or build physics events.

```bash
source /sw/packages/root/6.32.04/bin/thisroot.sh
./build/plot_jet_mcppmt_timing config/drift_chambers.json \
  ../goto/output/001172/run001172.root \
  ../goto/output/001172/rayraw1_run001172.tree.root \
  ../goto/output/001172/rayraw2_run001172.tree.root \
  output/001172/diagnostics/jet_mcppmt_timing
```

The shared `TimestampTools` reader unwraps24-bit Jet stamps (1024ns/count) into the AMANEQ epoch. For the initial diagnostic, every Jet/MCP candidate pair in the broad raw ±search window fills the raw dt histogram. Locate its maximum bin, take the median of raw dt candidates within the configured core around that bin as the offset, then fill `corrected_dt = Jet_stamp_time - MCP_time - offset` with the **identical pairs**. This is an empirical offset, not a measured stop-signal latency. The displayed core99.73% interval is conditional on that finite peak core, includes any background inside it, and must not be interpreted as a Gaussian3sigma interval or an automatically adopted event window. Full search-range histograms remain in the ROOT; raw images display offset +/- the configured half-width, corrected images display zero +/- that half-width. The local-TDC2D residual display range is controlled separately by `local_residual_plot_half_width_ns`. Raw and corrected dt plots are written with both linear y and `_logy`.

Outputs: `jet_mcppmt_timing.root`, `offsets.tsv`, and per-chamber raw/corrected timestamp-difference PNG/PDF plus X/Y local-TDC versus corrected-record-residual2D plots. The two clocks stay separate: local `tdc_lead` counts are converted only to **encoded common-stop ns** using nominal0.833333ns/count. They are not directly subtracted from a global stamp or promoted to absolute hit times. Stop/stamp latency, fine phase and spatial T0 calibration remain to be established.

The ROOT audit trees `{upstream,downstream}_record_candidates` retain every Jet record, including missing timestamp/MCP-candidate rows and overflow. They store global Jet/MCP ticks (1/1024ns), raw/corrected dt, candidate count, the nearest corrected-time MCP candidate identity, and original leading ch/count vectors plus their nominal common-stop-ns conversion. Nearest candidates in this **diagnostic** may be reused and are not adopted event matches; LR/finger coincidence, MCP veto and unique-hit/event adoption conditions are not applied.2D plots use that nearest candidate and retain every leading X/Y hit from each candidate record; they do not select one position per particle. Implementation: `src/analysis/diagnostics/PlotJetMcppmtTiming.cc`.


### Jet record coincidence (MCP offset corrected, +/-2 us)

`config/framework_jet.json` enables optional DC record attachment to physical events via
`physics.jet_matching_config = "config/drift_chambers.json"`. The regular
`config/framework.json` remains a configuration without Jet attachment. The dedicated
configuration keeps the current offset-corrected LR0/LR1 +/-10 ns, MCP HR8 reference,
100 ns accepted-MCP veto and unused-hit selection, with rayraw0 ADC input.

`src/eventbuild/JetRecordMatcher.h`, shared with `build_events`, unwraps the RAYRAW1/2
24-bit stamps into the AMANEQ epoch. For each accepted physical event in MCP order,
each stream independently supplies the nearest **unused** record satisfying
`abs(Jet_stamp_ns - MCP_ns - offset_ns) <= 2000`. Both endpoints are included;
ties prefer the earlier available timestamp. A selected record is consumed once.
The saved run1172 stamp offsets are upstream2933.982421875 ns and
downstream2934.0048828125 ns. These are empirical record-stamp offsets from
`output/001172/diagnostics/jet_mcppmt_timing/offsets.tsv`, not a calibration of the
local TDC/common-stop clock. They are stored under `timestamp_match` in
`config/drift_chambers.json`; using these offsets on a different run requires checking
its timing stability.

An unmatched chamber does **not** remove the physical event. `events` gains
`jet_has_match[2]`, `jet_entry[2]`, `jet_timestamp_ticks[2]`, `jet_raw_dt_ns[2]`,
and `jet_corrected_dt_ns[2]` (index0 upstream/rayraw1, index1 downstream/rayraw2).
Missing entries/ticks are -1 and missing differences are NaN. Raw source identities
and the complete matching configuration are saved as ROOT metadata
`jet1_input`, `jet2_input`, `jet_matching_configuration_json`. Internal TDC arrays stay
in their original decoded ROOT records, addressed by `jet_entry`.

To use this association while rebuilding physics events, for example:

```bash
./artbl 1172 --config config/framework_jet.json \
  --decoded-dir ../goto/output --output-dir output/jet_coincidence_2us --analysis tof
```

For event building alone (no subsequent analysis), the command used for this result is:

```bash
./build/build_events ../goto/output/001172/run001172.root \
  ../goto/output/001172/rayraw0_run001172.tree.root \
  output/jet_coincidence_2us/001172/events/physics \
  --event-selection mcppmt_unique --coincidence-window-ns 10 --mcppmt-veto-ns 100 \
  --jet-config config/drift_chambers.json \
  --jet1-root ../goto/output/001172/rayraw1_run001172.tree.root \
  --jet2-root ../goto/output/001172/rayraw2_run001172.tree.root
```

Run1172 retains all19548 physical events; upstream19530 and downstream19530 obtain
a record match. An independent search checks every chosen unused record and verifies
that all physical MCP/LR identities are identical to the preceding efficiency-scan
build (`output/jet_coincidence_2us/001172/validation.json`). The common-stop signal's
relationship to AMANEQ LR2/L0 must be confirmed before interpreting a subtraction
between a finger's global timestamp and the Jet's internal common-stop TDC. No such
internal-hit subtraction, absolute hit timestamp or position calibration is performed
by the record matcher.


### Internal Jet TDC peak plots for stamp-matched physical events

`build/plot_jet_tdc_peaks` reads `config/drift_chambers.json` and the event ROOT
created with Jet record matching. It is a standalone diagnostic, not an `artbl --analysis`
name. Run1172 example:

```bash
./build/plot_jet_tdc_peaks config/drift_chambers.json \
  output/jet_coincidence_2us/001172/events/physics/events.root \
  output/jet_coincidence_2us/001172/diagnostics/jet_tdc_peaks
```

Implementation: `src/analysis/diagnostics/PlotJetTdcPeaks.cc`. Settings read from this
JSON are `planes` (RAYRAW1/2, X ch25/Y ch13), `tdc` (32768 encoded counts;
nominal0.833333333333 ns/count), and `internal_tdc_plot` (`bin_width_counts:16`,
`display_range_ns:[0,11000]`). `timestamp_match` must agree with the event ROOT's
saved configuration; this tool does not rematch records or change the event selection.
It resolves the original DC ROOT inputs from saved `jet1_input`/`jet2_input` metadata,
checks record stamp identities, rejects reused matched records, and fills **every
leading hit** of each mapped plane from the matched records. Records without an X/Y
hit are retained in the audit. Overflow records and multiple hits are retained.

Outputs: `jet_tdc_peaks.root` (full encoded-range count/ns histograms and selected-record
audit trees), `peaks.tsv`, individual plane plots and 2x2 overviews
`jet_tdc_peaks_counts.{png,pdf}` / `jet_tdc_peaks_ns.{png,pdf}`, all with additional
`_logy` versions. The display is0..11000 ns; the ROOT includes the complete encoded
range. `Events` counts matched records with at least one hit in that plane; `Entries`
counts all leading hits. The peak is the center of the **most populated bin**, not a fit
or a T0 estimate. At16counts/bin the width is13.333333ns.

For run1172, the full-range maximum-bin centers are upstream X5080counts
(4233.333ns), upstream Y5720counts (4766.667ns), downstream X4424counts
(3686.667ns), downstream Y4584counts (3820ns). These remain **encoded common-stop
TDC values**, not finger-minus-Jet times or calibrated absolute drift times. No stop/L0
identity, cable delay, T0, hit disambiguation or spatial calibration is assumed.
