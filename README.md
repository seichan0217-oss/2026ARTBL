# 2026 Ar-TBL イベント解析

AMANEQ・RAYRAWのデータからイベントを作り、保存したイベントを使うTOF・チャンネル効率と、デコード済みROOTからの各種診断を実行するC++17 / ROOTのオフライン解析です。クイック解析は隣の `goto/` にあります。このプロジェクトのビルドと出力はそれぞれ `build/` と `output/` に入ります。

## 実行

KEKCCでのビルド例です。実行入口・設定検証・解析の実行計画もC++17で実装しています。ビルドにはROOTと `nlohmann/json.hpp`（ROOT同梱版も利用可）を使います。Pythonは不要です。ビルドすると `./artbl` がC++実行ファイル `build/artbl` へのリンクになります。

```bash
cd /group/itdc/tbl/hadron_tbl/Goto/artbl-framework
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DROOT_DIR=/sw/packages/root/6.32.04/cmake
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure

# イベント構築は明示的に実行（現行の選別条件・Jet照合）
./build/build_events 1187 --decoded-dir ../goto/output

# 物理イベントを対象にTOF・効率を解析
./artbl 1187 --from-events

# イベント選別なしのADC解析。raw_dirからデコードする
./artbl 1187 --analysis adc_baseline

# 保存済みのイベントから効率だけ再集計
./artbl 1187 --from-events --analysis efficiency
```

**入力モードは全解析で `--from-events` に統一しています。** 付けると物理イベント（またはそこから作成した保存済みヒストグラム）、付けないとイベント選別なしのデコード済みデータを使います。暗黙のイベントビルドや、逆のモードへのフォールバックは行いません。

| 指定 | 入力 | 例 |
| --- | --- | --- |
| `--from-events` あり | 保存済み物理イベント、または選別後の保存済み解析ROOT | `./artbl 1172 --from-events --analysis adc_baseline` |
| `--from-events` なし | イベント選別なしのRAYRAW・AMANEQ、またはその保存済み解析ROOT | `./artbl 1172 --analysis adc_baseline --decoded-dir output/decoded` |

TOF・効率・選別後のpedestal差し引きなど物理イベントが必須の解析は、フラグがなければ理由付きエラーになります。物理イベント入力に未対応の診断解析は、フラグを付けると理由付きエラーになります。組み合わせを実行前に検証するため、対応する解析だけが先に一部実行されることもありません。

`adc_time`・`adc_baseline`・`adc_baseline_gaussian`・`adc_signed_peaks` は両モードに対応します。旧 `--adc-time-source`・`--adc-baseline-source`・`--adc-peak-source` は互換指定として受け付けますが、フラグで決まるモードと矛盾するとエラーになります。省略するのが標準です。`adc_time` の既定横軸は物理イベントでL0相対時刻、選別なしで先頭sample基準の時間です。

`--config FILE` でTOF・効率などの設定、`--analysis-config FILE` でADC・診断などの設定を切り替えます。物理イベントの選別条件は保存されたイベントROOTに従い、解析JSONを変えるだけでは変更しません。イベントのトリガー・照合窓・ストリーム・サンプリング周波数・時刻補正値を変更した場合は `build_events` を別に実行して再構築します。`build_events RUN` は `framework.json` を読まず、選別オプションとJet用 `config/drift_chambers.json` を使う点に注意してください。実行時のROOTはCMakeに記録したパスを使い、`ARTBL_ROOT` で変更できます。

## イベントの定義

TOFと効率は共通の物理イベントを使います。標準はMCP-PMT（HR ch8）基準の`mcppmt_unique`です。MCPの前後100 ns以内に別のMCP leadingがある場合、その近接群のヒットをすべて除外します。LR ch0・ch1それぞれに固定オフセットを加え、補正後のMCP±10 ns窓内にleadingがちょうど1個ずつあり、両方とも未使用の場合に採用します。イベント時刻はHR ch8です。

RAYRAWはイベント時刻の4 µs前から同時刻までで最も近い1件を保存します。`physics.rayraw_stream` で使用する1ストリームを選択します（`default` または `rayraw0` など）。RAYRAWが見つからないイベントも保存します。

時刻は内部で1/1024 nsの整数tickです。物理イベントのROOTには配線表、HR補正値、HR ch0〜18のヒット有無とTDC/QTC、選択したRAYRAWの波形・最小ADCが入ります。HRヒットはHR ch8に対する時刻補正後、前後10 nsの窓で照合します。最小ADCの欠損は−1です。TOF解析はこのROOTを読み、現行マクロと同じフィットとカットを適用します。TOFの信号選択はJSON、ADCのサンプル数とカット範囲は `src/analysis/AnalyzeTof.cc` にあります。

L0は **LR ch2** です。各物理イベントの時刻（標準はMCP HR ch8、旧 `coincidence_span` はLR ch0・1の中点）に対して、`--l0-window-ns`（既定4000 ns）の前後で最も近いLR ch2のleadingを1件選びます。`lr_timestamp_ticks`・`lr_entry`・`lr_hit_index` はch0〜47に対応する長さ48の配列です（旧ROOTは長さ3）。L0時刻は `l0_timestamp_ticks` でも読め、照合有無を `l0_has_hit`、イベント時刻との差を `l0_dt_ns` に保存します。L0未照合でも物理イベントを保存し、その場合の `adc_time_l0_ns` は各サンプルともNaNです。L0未照合のイベントは効率の分母に残し、ADCの分子には加えません。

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
./build/build_events 1187 --decoded-dir ../goto/output --output-dir output/mcppmt_unique
./artbl 1187 --from-events \
  --config config/framework_mcppmt_unique.json --output-dir output/mcppmt_unique
```

`mcppmt_unique` はHR ch8（MCP-PMT）を時刻順に処理します。全leading MCPヒットとLRヒットから従来どおりオフセットを推定した後、全MCPヒットを対象に近接判定します。別のMCP leadingとの時間差が100 ns以下であれば両方とも除外し、連鎖する近接群も全員除外します。fingerの有無や、先に採用されたかどうかには依存しません。

fingerはLR ch0・ch1別に、オフセット補正後のMCP±10 ns（両端を含む）にある全leadingを数えます。片方でも2個以上あればイベントを除外し、両方にちょうど1個ずつある場合だけ採用します。既使用ヒットも窓内の多重度に数えます。除外した候補はヒットを消費しません。オフセット推定は選別前の全ヒットを使うため、今回の条件追加で校正対象は変わりません。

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

`adc_time_l0_ns` を持たない旧イベントROOTや、L0をLR ch0として作成した旧イベントROOTでは再構築が必要です。`./build/build_events RUN --decoded-dir BASE` でイベントを再構築してから、`--from-events` を使用してください。

## goto の既存解析をまとめて流す

既存のC++解析をこのプロジェクト内に移植しました。`../goto` のソースやビルド済みバイナリには依存しません。既存のデコード済みROOTを入力に使う場合だけ `--decoded-dir` を指定します。

```bash
# 解析名の一覧
./artbl --list-analyses

# イベント構築と、対応する全物理イベント解析
./build/build_events 1187 --decoded-dir ../goto/output --output-dir output/mcppmt_unique
./artbl 1187 --from-events --analysis all \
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

`--analysis` の既定は `both`（TOF・全10組の相関・効率）で、`--from-events` が必須です。`all` は現在の入力モードに対応する全解析を選びます。`diagnostics` はイベント選別なしの診断グループです。`--decoded-dir` は選別なし解析の入力場所を指定し、省略するとDATからデコードします。`--from-events` で全ヒット診断を同時指定することはできず、別のコマンドで実行してください。

| `--analysis` | 入力と内容 |
| --- | --- |
| `tof` | 物理イベント。ADC・QTCによるTOF、カット・フィット・相関と、`tof_pairs` を実行 |
| `tof_pairs` | 物理イベント。両読みTOF 4台＋MCP-PMTの全10組のTOF分布、端別QTCとの相関、QTCカット・領域別解析 |
| `efficiency` | 物理イベント。HR/LR・RAYRAW timestamp・L0過去3 µsのADC効率 |
| `qtc_landau` | 物理イベント。各検出器・各端のQTC分布とLandau fit（`--qtc-fit-model` でモデル変更） |
| `qtc_pair_sums` | 物理イベント。同じTOFシンチの両端QTCをスケーリングして加算。固定倍率と、補正前PMT1×PMT2のQTC相関にも対応 |
| `tof_qtc_sums` | 物理イベント。補正・加算QTCを使うTOF 4台＋MCP-PMTの全10組のQTC–TOF・QTC–QTC相関と時間補正fit |
| `adc_time` | 物理イベント（`--from-events`）またはRAYRAW全entry（省略時）。波形を重ねた時間／sample index対ADCの二次元ヒストグラム |
| `adc_peak_sums` | 物理イベント。指定ADC時間窓内の最小値を中心とした任意点数の生ADC和 |
| `adc_baseline` | 物理イベント（`--from-events`）またはRAYRAW全entry（省略時）。先頭のbaseline和−ch別sample index窓内の最小値を中心とする和 |
| `adc_baseline_gaussian` | 保存済み`adc_baseline.root`。ch別のGaussian fit。pedestal runにも使用 |
| `adc_pedestal_subtract` | 保存済みbaseline分布。pedestal runのσを固定し、選別なし分布でfitしたGaussianを選別後に重ねて差し引く |
| `adc_pedestal_template` | 保存済みbaseline分布。実測pedestal形状の倍率を選別なし分布で決め、選別後から差し引く。表示する差分の負binは0 |
| `adc_baseline_pair_sums` | 保存済みbaseline分布。同一イベントのch1＋2・ch5＋6をpedestal位置と信号ピークで補正・加算し、規格化pedestalを差し引く |
| `adc_threshold_efficiency` | 保存済みbaseline分布と固定校正ROOT。スケール済みpedestalペア和の99.865%分位点を閾値に、物理イベント数を分母として効率を計算 |
| `timestamps`, `compare`, `timestamp_diff` | デコード済みROOT。HR/LR/RAYRAW時刻の出力、照合、時刻差 |
| `channel_diff` | デコード済みAMANEQ。オフセット補正を含むHR/LR各chの時刻差とクロス比較。RAYRAW比較には物理イベント用ストリームを使用 |
| `interhit_time` | デコード済みAMANEQ。HR/LR各chの隣接leading間隔 |
| `rate_qtc` | デコード済みAMANEQ。HR/LR各chのレート・QTC分布 |
| `waveforms`, `matched_waveforms` | 各RAYRAWストリームの指定entry、またはHR/LRと照合した波形 |
| `rayraw_pulse_height` | 各RAYRAWストリームのADC最小・最大・7点和。全件、HR/LR照合、旧MCP-PMT一致の分布 |
| `lr_lookback` | デコード済みROOT。LR ch2を基準にHR/LR全64ch・RAYRAW timestampの過去0〜10 µsをスキャン |
| `tof_qtc`, `tof_adc`, `adc_qtc` | デコード済みROOTから独自に照合したTOF–QTC、TOF–ADC、ADC–QTC相関 |
| `pedestal` | 各RAYRAWストリームの全件ADC分布を作り、ch1・2・5・6のペデスタルをfit |
| `pedestal_sum` | RAYRAWの最小値を中心とした任意点数のADC和、参照runによるpedestal補正。時刻順の分割fitにも対応 |
| `adc_signed_peaks` | RAYRAW全entry（省略時）または物理イベント（`--from-events`）。「pedestal平均−ADC和」の分布と信号fit。Poisson-Gammaなどのモデルを選択可能 |
| `adc_pair_sums` | 保存済みRAYRAW解析。同一entryのch1＋2・ch5＋6をピーク位置でスケーリングして加算。固定倍率にも対応 |
| `legacy_efficiency` | 比較用の旧方式。LR ch2過去1.5 µsにあるHR ch8・LR ch0・1一致を分母とする効率 |

実行例：

```bash
./artbl 1172 --from-events --analysis tof_qtc_sums
./artbl 1172 --from-events --analysis adc_baseline
./artbl 1172 --from-events --analysis adc_signed_peaks --adc-peak-source physics --adc-peak-model poisson_gamma
./artbl --from-events 1172 --analysis adc_pedestal_template
```

`--from-events` で対象集団を決めます。TOF・QTC和・効率・pedestal差し引き・baselineペア和は物理イベント専用です。時刻診断・従来の波形照合・`pedestal_sum`・`adc_pair_sums` などは選別なし専用です。対応一覧は `./artbl --list-analyses` で確認できます。保存済みヒストグラムを入力とする解析は、同じモードで入力ROOTを先に作成してください。

`tof` と `efficiency` は共通の物理イベントを使い、別の効率用イベントは作りません。デコード済みROOTの診断は `physics.event_selection` による選別を適用しません。`legacy_efficiency`、ADC分布の `mcppmt` モード、診断用のTOF相関は、それぞれ旧解析の照合・重複の扱いを引き継いでいます。廃止済みの `adc_peaks` は指定できません。符号付き分布には `adc_signed_peaks` を使います。

既定のJSONは次のとおりです。`src/driver/Configuration.cc` が解析名を検証し、`src/driver/Execute.cc` と `src/driver/AnalysisPlan.cc` が入力に応じたC++コマンドを組み立てます。

| 設定ファイル | 対象 |
| --- | --- |
| `config/framework.json`（`--config FILE`） | `tof`・`tof_pairs`・`efficiency`などの設定。物理イベントの選別条件は保存済みイベントROOTに従う |
| `config/analysis.json`（`--analysis-config FILE`） | 診断解析、ADC baseline・pedestal・ペア和・閾値効率、QTC固定倍率・検出器相関、共通ヒストグラム出力などの設定 |

診断の各解析の `arguments` は、そのC++コマンドのオプションの配列です。例えば `waveforms.arguments` に `["--ch", "9", "--x-min", 0, "--x-max", 60]`、`waveforms.entries` に `[0, 1]` と指定できます。各ツールのオプションは `./build/<コマンド名> --help` で確認できます。

Jet診断は現時点では `--analysis` に登録されておらず、以下のC++コマンドを直接実行します。設定は `config/drift_chambers.json` です。入力とコマンド例は後半の各Jet解析の説明を参照してください。

| コマンド | 内容 |
| --- | --- |
| `./build/plot_drift_chamber_xy` | デコード済みROOTの同一record内X・Yヒットの二次元分布 |
| `./build/plot_jet_mcppmt_timing` | Jet recordのstampとMCP-PMT時刻の差、オフセットの確認 |
| `./build/plot_jet_tdc_peaks` | イベント同期済みrecord、または全recordの内部TDC分布 |
| `./build/plot_jet_xy_centered` | 内部TDCピークを原点とした、同一record内の全X×Yの分布 |
| `./build/plot_jet_finger_timing` | stopとL0の関係を仮定したfingerとの内部TDC時間差の診断 |
| `./build/plot_jet_first_hit` | 各recordで最大leading TDCを1つずつ選ぶ最初のヒットのX・Y分布 |
| `./build/survey_jet_channels` | 全chのヒット状況・最大TDC・ch間相関と、X/Y欠損recordの他ch調査 |

`rayraw_pulse_height` は共通の `arguments` に加え、`modes`・`window_ns`・`coincidence_ns` を持ちます。照合窓とHR/LR指定はモードに合わせて組み立てます。`pedestal` の入力は必ず全件・1024binで別に作るため、ADC分布のbinや照合モードを変えても影響しません。既定の `--skip-empty` は空のchをフィットせず `pedestal_status.tsv` に `no_samples` と記録します。サンプルのないストリームでも時刻の解析は継続します。破損データや欠損ヒストグラムはエラーになります。手動のペデスタルフィットも `src/analysis/diagnostics/fit_pedestal_manual.C` にあります。run/ch・範囲・初期値を編集し、必要なら関数の引数で入力ROOTと出力ディレクトリを指定してください。

RAYRAWは既定で見つかった全ストリームを処理します。標準名と番号付きファイルが同じ実体を指す場合は重複しません。`rayraw_streams` を `"physics"` にすると物理イベント用の1ストリーム、`["rayraw0", "rayraw2"]` のような配列にすると指定したストリームだけを使います。

出力は `output/<run>/diagnostics/` 以下です。ボード別は `hr/`・`lr/`、RAYRAW別は `rayraw0/` などに分かれます。各実行の日時フォルダには入力モード・実際の解析一覧を記録する `analysis_input.json`、両方の設定JSON、ジョブごとのログ、実行コマンドと終了コードを記録する `jobs.json` を保存します。失敗したジョブで停止し、該当ログの場所を表示します。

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

# 構築から行う場合も、構築と解析は別コマンド
./build/build_events 1187 --decoded-dir ../goto/output --output-dir output/mcppmt_unique
./artbl 1187 --from-events --analysis tof_pairs \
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

`output/001172/events/physics/events.root` の `events` treeを読み、RAYRAW照合済みイベントのADC波形を使います。固定run1173ペデスタルGaussian平均から、設定時間窓内の最小値を中心とした5点和を引きます。現在の時間窓は先頭サンプル基準250〜400 ns、75 MHzです。最小値と前後2点がすべて窓内にある場合だけ採用し、負の補正値も保持します。L0・QTC・ADCの追加カットはありません。保存イベントの選別条件・重複の扱いを引き継ぎます。`--from-events` ではデコードやイベントビルドを実行しません。これを省略するとイベント選別なしのRAYRAW解析になります。イベントビルドは行いません。

物理イベント版の出力は `output/001172/adc_signed_peaks/`（PNG・PDF・TSV・ROOT）です。RAYRAW全件の結果は従来の `diagnostics/rayraw0/adc_signed_peaks/` に残ります。`--adc-peak-model gaussian` などのモデル指定も共通です。ROOTに入力イベントパス、イベントビルド設定、物理イベント総数・RAYRAW照合件数、ch別波形件数・有効和・窓端による除外数を保存します。`adc_signed_peaks.pedestal_roots` はイベントに用いたRAYRAW streamの固定校正を指定してください。入力は `--from-events` ありでphysics、省略時にrayrawです。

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

## MCP・fingerの多重ヒット除外

現行の `build_events` では次を既定にしています。

| オプション | 既定値 | 意味 |
| --- | --- | --- |
| `--mcppmt-veto-ns` | `100` | 他のMCP leadingとの距離の上限。100 nsを含む。0でMCP近接除外のみ無効 |
| `--mcppmt-veto-policy` | `reject_all` | 近接するMCPを両方とも除外。`keep_first` で以前の採用済みMCP起点の片側veto |
| `--coincidence-window-ns` | `10` | 補正後のMCPを中心とした各fingerの±窓幅 |
| `--finger-hit-policy` | `single` | LR ch0・ch1それぞれの窓内leading数がちょうど1個。`nearest` で以前の最近傍未使用ヒット選択 |

新しいhit-policyオプションは `mcppmt_unique` 専用です。`coincidence_span` は以前の方式を保持し、新しいオプションを明示するとエラーになります。旧方式を対照として再現する場合は、`--mcppmt-veto-policy keep_first --finger-hit-policy nearest` を指定します。

`events.root` の `build_config` に両policyと窓・ヒット数の数え方を保存します。`event_selection_summary` treeと `selection_summary.tsv` に、全MCP数・MCP近接除外・旧veto除外・finger多重除外・finger不足・採用数を保存します。除外理由の集計順はMCP近接→旧veto→finger多重→finger不足です。LR0・LR1別の多重件数だけは重複し得ます。

選別本体は `src/clock/TimestampTools.cc` の `findUniqueMcppmtCoincidences`、既定値・CLI・ROOTへの記録は `src/eventbuild/BuildEvents.cc` にあります。builderは `framework.json` / `analysis.json` を読みません。CLIオプションで指定し、run番号形式でJetも付ける場合のみ `config/drift_chambers.json` を読みます。既存イベントへ条件を適用するには明示的に再構築します。

```bash
# 新条件。保存済みのdecoded ROOTから再構築し、別の出力先へ保存
./build/build_events 1172 --decoded-dir output/decoded --output-dir output/event_multihit_check

# 同じ入力で旧条件を再現
./build/build_events 1172 --decoded-dir output/decoded --output-dir output/event_multihit_old \
  --mcppmt-veto-policy keep_first --finger-hit-policy nearest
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
./artbl 1172 --analysis adc_pair_sums \
  --output-dir output/pedestal_sum_5_sigma1

# 他の保存済みモデルでピーク合わせをする場合
./artbl 1172 --analysis adc_pair_sums --adc-peak-model gamma \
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

このモードはイベントビルドを行わず、`analysis.json` の `rayraw_streams` で選んだ各ストリームの全entryを集計します。既定の横軸は `sample`（ch内のsample index × `1000 / adc_sample_rate_mhz` ns）、`index` も指定できます。L0相対時間にはAMANEQとの照合が必要なので指定できません。ADC値は生値で、ADC時間窓カットやペデスタル補正は掛けません。出力は `output/<run>/diagnostics/rayrawN/adc_time_sample/` または `adc_time_index/` のPNG・PDF・ROOT・TSVです。`--adc-time-channels`・`--adc-time-bin-width` も使えます。ROOTとTSVに入力種別とRAYRAW entry数を記録し、物理イベント数と区別します。ADCサンプルが空のストリームは、`status=no_adc_samples` と件数をROOT・TSVに残し、PNG/PDFを省いて次へ進みます。低レベルの `build/analyze_adc_time` では `--skip-empty` を付けたときの動作です。`--from-events` を付けると保存済み物理イベントを使います。省略時はこのRAYRAW全entryモードです。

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
./artbl 1172 --analysis adc_pair_sums --output-dir output/adc_peak_window_250_410ns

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
./artbl 1172 --analysis tof_qtc,tof_adc,adc_qtc \
  --decoded-dir output/decoded --output-dir output/001172_noveto \
  --analysis-config config/analysis_adc_window_250_410ns.json
```

**これらはデコード済みROOTを独自に照合する診断解析です。** `--from-events` は指定できません。物理イベントの補正QTC和との相関は `--from-events --analysis tof_qtc_sums` を使います。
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
`lr_sync_offsets`にch0〜47別の`timestamp_shift_ns`・校正ペア数（ch2は補正0、追加chは下記参照）、`build_config`に`lr_offset_correction`・`lr_calibration_window_ns`と時刻の定義を保存します。既存イベントROOTは書き換わらず、新条件を使うには再ビルドが必要です。

フレームワークの`channel_diff`診断でも`analysis.json`の`channel_diff.lr_offset_correction=true`、`lr_calibration_window_ns=1000`で同じLR補正を使います。HR基準のHR−LR・RAYRAW−LRを補正し、LR基準のジョブは従来通りです。

`channel_diff`の補正済みヒストグラムは横軸を`時刻差 + offset (ns)`とし、図中の`offset`には時刻差に加える補正量を表示します。LRの生timestampに加える補正とは符号が逆です。

### baseline ADCからGaussianの予測件数を直接差し引く

```bash
./artbl --from-events 1172 --analysis adc_pedestal_subtract
```

保存済みの3ファイルを使います。σはrun1173の `diagnostics/rayraw0/adc_baseline_gaussian/adc_baseline_gaussian.root`、fitする分布はrun1172の `diagnostics/rayraw0/adc_baseline/adc_baseline.root`（選別なし）、引き算の対象は `adc_baseline/adc_baseline.root`（物理イベント選別あり）です。デコードやイベントビルドは実行しません。

**fitは選別なし分布にのみ行います。** σを固定し、Gaussianの規格化・平均をχ² fitします。**Gaussianのピーク位置（平均）の許容範囲は0〜10 ADC**です。これはfitに使う横軸範囲とは独立したパラメータ制約で、境界に達したfitは `mean_at_limit` と記録してそのまま使います。既定のfit範囲はchごとに `[-3σ, 0)`（ADC値、bin中心で判定）、空binを除いた観測誤差√Nを使います。設定JSONの `adc_pedestal_subtract.fit_range: [-60, 10]` で共通範囲、`fit_ranges: {"1": [-80, 10]}` でch別に指定できます。`pedestal_run`（既定1173）・`stream`（rayraw0）・`pedestal_root`（Gaussian校正ROOTの明示指定、nullなら同じ出力ルートのpedestal_run）も設定できます。

**fitした高さ・平均・σを変えず、倍率1で選別後の分布に重ねます。** fit範囲外にもGaussianを延長して、全通常binで `差し引き後 = max(0, 選別後のbin件数 − Gaussianのbin積分による予測件数)` を保存します。各binから実際に取り除く件数は `min(選別後の件数, Gaussian予測件数)` です。Gaussianの方が高ければそのbinは0となり、低ければその予測件数だけ引きます。選別後のfit・件数合わせ・規格化はしません。イベントROOTを削除・書換する処理ではなく、ヒストグラムの差です。under/overflowは保持します。

出力は `output/001172/adc_pedestal_subtract/` にROOT・TSV・PNG/PDF。`adc_pedestal_subtract_chN` は左から選別なしfit、選別後への重ね描き、差し引き後です。ROOTには `unselected_chN`、`selected_chN`、`pedestal_gaussian_chN`、`pedestal_template_chN`（Gaussian全体）、`pedestal_removed_chN`（実際に差し引いた件数）、`signal_subtracted_chN` と元fit結果を保存します。差し引き後の `GetEntries()` と右上のEntriesは **入力Entries − 実際に差し引いた件数の和** に更新します。件数はGaussianの予測に応じた小数を保持します。通常binのIntegralも非負です。under/overflowは変更せず、Entriesではその元の件数を維持します。TSVにも元の件数・Gaussian全体の予測件数・実際に引いた件数・残ったEntriesとIntegralを記録します。

正の値が残るbinの誤差には元のbin誤差とGaussianの規格化・平均のfit共分散を反映します。0に切り上げたbinの誤差は局所微分による近似で0とします（境界の信頼区間を意味しません）。固定σの校正誤差と、選別後データと選別なしfitの重複による相関は含めません。Gaussian由来の相関を再計算する勾配とfit共分散をROOTに保存します。

### 実測pedestalテンプレートでのbaseline ADC差し引き

```bash
./artbl --from-events 1172 --analysis adc_pedestal_template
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
./artbl --from-events 1172 --analysis adc_baseline_pair_sums
# AC専用の設定を選ぶ場合
./artbl --from-events 1172 --analysis adc_baseline_pair_sums --analysis-config config/analysis_ac_baseline.json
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
./artbl --from-events 1172 --analysis adc_threshold_efficiency \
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

The normal `./artbl ... --from-events --analysis adc_threshold_efficiency` command still uses the same `analysis_adc_threshold.json` settings and now exports both y-axis versions whenever `plots` is true.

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

Current JC plots adopt `1 TDC count = 0.625 ns` provisionally from the reference JC analysis. The earlier0.833333ns/count value came from shared75MHz firmware whose identity with the deployed bitstream is unverified. With the current setting,32768counts span20.48microseconds. Plots keep encoded counts without modulo unwrapping or T0 correction. The ns axis is `raw_count * nominal_tick_ns`, not a calibrated absolute hit time. Each default64-count raw-XY bin spans40ns; record stamp units remain1024ns/count.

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

Outputs: `jet_mcppmt_timing.root`, `offsets.tsv`, and per-chamber raw/corrected timestamp-difference PNG/PDF plus X/Y local-TDC versus corrected-record-residual2D plots. The two clocks stay separate: local `tdc_lead` counts are converted only to **encoded common-stop ns** using the configured local tick (currently0.625ns/count). They are not directly subtracted from a global stamp or promoted to absolute hit times. Stop/stamp latency, fine phase and spatial T0 calibration remain to be established.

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

Run-number convenience mode decodes raw input and attaches Jet records by default:

```bash
./build/build_events 1171
```

This reads `run001171.dat` and the RAYRAW streams (including `rayraw0/1/2_run001171.dat`)
from `/group/itdc/tbl/hadron_tbl/2026ARTBL22/rawdata/2026artbl22/data/00`, using the
sibling `build/decode_raw` executable. Required AMANEQ/RAYRAW0/1/2 raw files are checked
before decoding. A decoder failure stops event building. Default ROOT outputs are
`output/decoded/001171/`; the event file is `output/001171/events/physics/events.root`.
These defaults are anchored to the project source directory at build time, including
`config/drift_chambers.json`, so invocation from another working directory works.
The current default selection is corrected LR0/LR1 +/-10 ns around MCP HR8,
symmetric rejection of all MCP hits separated by at most 100 ns, exactly one leading per finger inside the corrected window, and no hit reuse. Jet association uses the JSON's
`timestamp_match` section (currently +/-2000 ns and the run1172 measured offsets).
This command does not read `framework.json`; selection defaults are in
`src/eventbuild/BuildEvents.cc`, and run-mode paths/decode planning are in
`src/eventbuild/BuildEventRun.h`.

```bash
# Check commands and paths without decoding or creating output.
./build/build_events 1171 --dry-run
# Overrides use base directories, with the six-digit run appended automatically.
./build/build_events 1171 --raw-dir /path/to/raw --output-dir /path/to/results
# Reuse decoded ROOT instead of decoding raw again.
./build/build_events 1171 --decoded-dir output/decoded
```

Run mode decodes again on each invocation unless `--decoded-dir` is specified;
`--raw-dir` and `--decoded-dir` are mutually exclusive. `--jet-config JSON` and the
selection/window options remain overridable. The explicit ROOT-file form below keeps
its previous exact output-directory semantics and optional Jet association.

After explicitly building events with the association below, analyze them with:

```bash
./artbl 1172 --from-events --config config/framework_jet.json \
  --output-dir output/jet_coincidence_2us --analysis tof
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

For the same plots **without physical-event selection or record-stamp coincidence**:

```bash
./build/plot_jet_tdc_peaks config/drift_chambers.json --all-records \
  ../goto/output/001172/rayraw1_run001172.tree.root \
  ../goto/output/001172/rayraw2_run001172.tree.root \
  output/jet_all_records/001172/diagnostics/jet_tdc_peaks
```

This mode reads both decoded `tree` inputs independently, keeps every record including
missing-stamp, hitless and overflow records, and fills all leading ch25/ch13 hits.
It reads only `tdc`, `planes` and `internal_tdc_plot` from the JSON; no event ROOT or
`timestamp_match` configuration is required. The legend uses `Total records` in place
of `Matched records`. `Events` still counts records containing a hit in that plane;
`Entries` counts leading hits. The full-record audit uses `event_number=-1`, and
metadata `selection_mode=all_records`, `physics_events=-1` explicitly marks that
there is no physical-event association/denominator. The four-plane layout, units,
16-count bins, display range, linear/log-y PNG/PDF outputs are otherwise the same.
Existing selected outputs are preserved by using the separate `jet_all_records` path.

Implementation: `src/analysis/diagnostics/PlotJetTdcPeaks.cc`. Settings read from this
JSON are `planes` (RAYRAW1/2, X ch25/Y ch13), `tdc` (32768 encoded counts;
currently0.625 ns/count), and `internal_tdc_plot` (`bin_width_counts:16`,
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
counts all leading hits. Legends list chamber/plane, Events, Matched records, Entries,
Std Dev, then Overflow records; peak-bin information stays in `peaks.tsv` and is omitted
from the plot legend. Axes are labeled `Elapsed record timestamp [ns]` (or `[count]`)
and `hits` as requested; the plotted values remain the internal common-stop TDC,
not the global record stamp or elapsed run time. The peak is the center of the **most populated bin**, not a fit
or a T0 estimate. At16counts/bin the current width is10ns.

For run1172, the full-range maximum-bin centers are upstream X5080counts
(4233.333ns), upstream Y5720counts (4766.667ns), downstream X4424counts
(3686.667ns), downstream Y4584counts (3820ns). These remain **encoded common-stop
TDC values**, not finger-minus-Jet times or calibrated absolute drift times. No stop/L0
identity, cable delay, T0, hit disambiguation or spatial calibration is assumed.


### Peak-centered Jet X/Y planes (provisional coordinates)

`build/plot_jet_xy_centered` reads the previously generated `jet_tdc_peaks.root`,
including its selected-record audit, and makes upstream/downstream X/Y plots.
Implementation: `src/analysis/diagnostics/PlotJetXYCentered.cc`. Example:

```bash
./build/plot_jet_xy_centered config/drift_chambers.json \
  output/jet_coincidence_2us/001172/diagnostics/jet_tdc_peaks/jet_tdc_peaks.root \
  output/jet_coincidence_2us/001172/diagnostics/jet_xy_centered
```

This is a standalone diagnostic, not a new `./artbl --analysis` name. The JSON sections
read are `tdc`, `planes`, and `peak_centered_xy_plot`. Plane mapping and local TDC units
must agree with the source peak ROOT. The zero point of each plane is obtained from
the maximum-bin center of its saved `*_tdc_counts` histogram (the same peak estimator
as the preceding1D analysis); no new fit or event selection is applied. For run1172,
upstream X/Y zeros are5080/5720counts and downstream X/Y4424/4584counts.

The plotted time coordinates are `dx_ns = (tdc_X - peak_X)*nominal_tick_ns` and
`dy_ns = (tdc_Y - peak_Y)*nominal_tick_ns`. An additional provisional mm view uses
each plane's supplied velocity: `x_mm = vx*dx_ns`, `y_mm = vy*dy_ns`. Positive is
increasing encoded TDC on both axes; physical fence/zenith orientation is not calibrated.
The existing `t0_tdc_count`, `coordinate_sign`, and spatial calibration fields remain
unset. Centering the separate1D modes does not force the2D joint mode to be at zero.

Only X/Y leading hits **within the same selected Jet record** are paired, with all
Cartesian combinations retained, including multiple hits and overflow. A record with
nx X hits and ny Y hits contributes nx*ny entries. No one-particle hit selection or
cross-record/cross-chamber pairing is introduced. For run1172, upstream has19511
records with both planes and407233 pairs; downstream17449 records with both planes
and2812651 pairs. All19530 matched records per chamber remain in the pair-count audit.

Settings `peak_centered_xy_plot.bin_width_counts:64` determine53.333ns bins and
about2.3--2.4mm bins depending on plane velocity. Symmetric odd-bin axes put zero
exactly at a bin center. PNG/PDF display ranges are `display_range_ns:[-2000,2000]`
and `display_range_mm:[-80,80]`; histograms saved in `jet_xy_centered.root` keep all
pairs over the full encoded residual range. Origin lines are red dashed lines.
Outputs include per-chamber and combined `*_xy_centered_ns`/`*_xy_centered_mm`
PNG/PDF (linear color and `_logz`), `summary.tsv`, and ROOT histograms, source/config
metadata, peak origins, and per-record pair counts. `Events` is records with both planes;
`Entries` is Cartesian hit pairs.


### Finger/Jet timing comparison with an explicit L0 stop proxy

`src/analysis/diagnostics/PlotJetFingerTiming.cc` adds the standalone executable
`build/plot_jet_finger_timing`. It uses the same physics events and selected Jet-record
audit as the preceding TDC analysis. **The relationship between the deployed Jet
common-stop and the signal recorded as LR ch2/L0 is still unconfirmed.** These plots
are a provisional calculation under the explicit assumption that common-stop follows
LR2/L0 with a fixed latency. They must not be labeled calibrated absolute hit times.

```bash
./build/plot_jet_finger_timing config/drift_chambers.json \
  output/jet_coincidence_2us/001172/events/physics/events.root \
  output/jet_coincidence_2us/001172/diagnostics/jet_tdc_peaks/jet_tdc_peaks.root \
  output/jet_coincidence_2us/001172/diagnostics/jet_finger_timing_l0_proxy
```

This executable is not an `./artbl --analysis` name. It reads `tdc`, `planes`, and
`finger_timing_plot` from `config/drift_chambers.json`; the last section explicitly
sets `stop_reference:"LR ch2 L0 proxy"`, `stop_l0_relation_confirmed:false`, and
`stop_minus_l0_fixed_offset_ns:0`. No physical time calibration is asserted by that
zero constant. If encoded local TDC is `D = stop - Jet_hit + encoding_constant`,
and `stop = L0 + fixed_latency`, then the plotted expression

`F_i = D + (raw_finger_i_time - raw_LR2_time)/1024 - configured_fixed_latency_ns`

has the event dependence of `finger_i - Jet_hit`, with unknown fixed stop/encoding
constants retained. Finger1 is LR0 and finger2 LR1. Raw finger timestamps are used;
the LR synchronization shifts used for the MCP coincidence selection are not added
again in these differences. The global record stamp is not subtracted from the local
TDC. The source physics event ROOT must be exactly the one recorded in the peak
ROOT metadata, and its matched Jet entries are checked against the selected-record
audit. Every mapped local leading hit, including multiple hits and overflow, is kept.
An L0 timestamp is required for the comparison; original physical-event and matched
record ROOT files are unchanged. Missing-L0 records stay in the diagnostic audit with
no converted values. The original-TDC overlay uses the identical L0-valid hit sample.

The three curves are blue=internal TDC, red=finger1/L0 proxy, green=finger2/L0 proxy.
`jet_finger_timing.{png,pdf}` shows the uncentered comparison for all four planes.
`jet_finger_timing_centered.{png,pdf}` separately subtracts each curve's maximum-bin
center so their shapes can be compared. Each has `_logy` variants and individual
plane versions. `finger1_minus_l0`/`finger2_minus_l0` are controls over all L0-valid
physical events. ROOT keys remain descriptive source names; short series names in
plots belong to disposable drawing copies only.

`finger_timing_plot.bin_width_counts:16` currently gives10ns bins; the historical results below used13.333333ns bins. Binning is performed
in encoded count units, with exact integer boundary handling, then axis limits and
filled moments are converted to ns. This preserves the original TDC bin boundaries.
The main display range is0..11000ns and centered range-1200..1200ns; full histograms
are retained. `peaks.tsv` records the most populated-bin centers and full-distribution
standard deviations, with no fit. A broad distribution's maximum bin can move under
small timing shifts/rebinning; it should not be used alone to infer a width change.

Run1172 has19548 physical events, all with recorded L0. `finger1-L0` has mean
-1176.13848ns and standard deviation1.07994ns; `finger2-L0` has mean-1171.37180ns
and standard deviation1.14589ns. Thus the observed proxy correction is mostly a
constant translation by about-1.17us. Full-distribution widths are almost unchanged:
upstream X511.970ns ->511.953/511.950ns (finger1/2), upstream Y552.798ns
->552.775/552.772ns, downstream X1151.650ns ->1151.654/1151.652ns, downstream
Y1411.646ns ->1411.641/1411.651ns. These statistics include all retained tails/hits;
they are not fitted signal-core widths. Peak locations still include unknown fixed
offsets and use the finite13.333ns binning.

`jet_finger_timing.root` stores full raw and centered histograms, correction controls,
per-record raw channel/count arrays, raw reference timestamps, correction terms and
converted proxy values, plus configuration/input/assumption metadata. The synthetic
integration test verifies correction sign, finger identity, removal of injected stop
jitter, missing-L0 handling, retained records/overflow, and original integer bin edges.


### Current JC time and coordinate convention

`config/drift_chambers.json` now adopts **0.625 ns/count**, provisionally following the
reference JC analysis. The record stamp remains **1024 ns/count**; matching offsets
and coincidence windows are unchanged. `first_hit_plot.coordinate_sign=-1` and
`peak_centered_xy_plot.coordinate_sign=-1` define coordinates as
`(peak_count-selected_count)*0.625`, multiplied by the plane's drift velocity for mm.
The sign is a plotting convention, not a verified fence/zenith orientation.
The maximum-per-record selection, peak estimator and record sample are unchanged.
At 16 counts/bin the TDC bin width is10 ns; at64 counts/bin the XY width is40 ns.
Historical results below that explicitly quote0.833333 ns/count used the earlier
provisional clock setting. Existing ROOT products retain the configuration used when
they were produced; regenerate their TDC input ROOT before using the new setting.

### First Jet hit: largest encoded leading TDC per plane

`src/analysis/diagnostics/PlotJetFirstHit.cc` adds standalone diagnostic
`build/plot_jet_first_hit`. It reads the original all-hit `jet_tdc_peaks.root` selected
record audit. The matched physical events, record identities and stamp coincidence
conditions are reused. For each record, independently select the **numerically largest
raw leading TDC** in X ch25 and Y ch13. An unsorted vector is searched in full; equal
maxima use the first original vector index. A valid TDC count0 is retained. Missing
planes remain missing. Overflow records and counts near32767 are kept; there is no
modulo unwrapping, additional time gate, L0-proxy correction or new event rejection.
This follows the requested numerical first-hit definition; it does not establish that
independently chosen X/Y hits come from the same particle.

```bash
./build/plot_jet_first_hit config/drift_chambers.json \
  output/jet_coincidence_2us/001172/diagnostics/jet_tdc_peaks/jet_tdc_peaks.root \
  output/jet_coincidence_2us/001172/diagnostics/jet_first_hit
```

For all records without stamp matching, using each **maximum-per-record hit**
distribution's peak as its own zero:

```bash
./build/plot_jet_first_hit config/drift_chambers.json \
  output/jet_all_records/001172/diagnostics/jet_tdc_peaks/jet_tdc_peaks.root \
  output/jet_all_records/001172/diagnostics/jet_first_hit_centered \
  --center-on-first-hit-peaks
```

The flag sets the effective `first_hit_plot.origin_mode` to `first_hit_peak` for this
invocation; `original_all_hit_peak` remains the JSON default for earlier comparisons.
The first pass forms one maximum-TDC hit per record in each plane (including one-plane
records), then uses its full-range maximum-bin center as the zero. The second pass
pairs independently selected maxima within the **same** record and fills
`dx=coordinate_sign*(max_X-zero_X)*tick`, `dy=coordinate_sign*(max_Y-zero_Y)*tick`, with optional velocity conversion
to provisional mm. Missing-plane records do not enter XY; overflow and all encoded
values remain. No cross-record pairing or timing cut is introduced. Source
`selection_mode=all_records` is propagated, and `fixed_origins_json` records both the
original all-hit peaks and the actual `xy_zero_count`/`zero_source` used. The effective
configuration is stored in the output ROOT. A histogram mode, not a fit or a geometrical
center calibration, defines the zero. No claim of absolute physical X/Y signs is made.

This is not an `./artbl --analysis` name. JSON sections read: `tdc`, `planes`, and
`first_hit_plot`. Settings `tdc_bin_width_counts:16` and `xy_bin_width_counts:64`
control the1D and2D bins. The1D plots include full encoded range and a separate
`tdc_zoom_range_ns:[0,11000]` overview. XY display ranges are
`xy_display_range_ns:[-2000,2000]`, `xy_display_range_mm:[-80,80]`. Histograms keep
all selected points, including those outside the display zoom. Binning uses encoded
count units before axes and exact filled moments are scaled to ns/mm.

Each1D plane histogram gets one entry per record containing a leading hit in that
plane. XY gets **one point per record with both selected planes**, not all Cartesian
combinations. The XY origins stay fixed to the **original all-hit** source histogram
maximum-bin centers: upstream X/Y5080/5720counts, downstream4424/4584counts. The
first-hit distribution's new peak is reported in `first_hit_peaks.tsv` but does not
replace those comparison origins. `fixed_origins_json` in ROOT records the origins.
Provisional mm is `velocity*coordinate_sign*(selected_count-original_peak_count)*nominal_tick`;
physical X/Y signs are uncalibrated. With the current sign -1, decreasing encoded TDC is positive.

Run1172 retains19530 matched records per stream. Selected1D entries are upstream
X19511/Y19511, downstream X17717/Y18590. XY entries are upstream19511 and
downstream17449, equal to their `Events` counts. The largest-TDC1D peak centers are
upstream X5608counts (4673.333ns), upstream Y5720counts (4766.667ns), downstream
X4856counts (4046.667ns), downstream Y4840counts (4033.333ns). Downstream X has5
selected values at32767 and Y2; these are kept according to the numerical selection.

Outputs in the separate `jet_first_hit` directory:
- `jet_first_hit.root`: full count/ns1D and fixed-origin ns/mm2D histograms, config,
  input/origin metadata, and `rayraw{1,2}_first_hits` audit trees with raw input hit
  multiplicity, selected value, original vector index, validity flags and overflow.
  Every matched record is kept, including missing planes (count/index-1, timesNaN).
- `jet_first_tdc_ns`/`jet_first_tdc_counts`: four-plane PNG/PDF overviews, linear and
  `_logy`; `jet_first_tdc_ns_zoom` provides the configured time zoom. Individual
  plane plots are also saved.
- `jet_first_xy_ns`/`jet_first_xy_mm`: combined upstream(left)/downstream(right) and
  individual chamber PNG/PDF, linear color and `_logz`.
- `summary.tsv`, `first_hit_peaks.tsv`, configuration/log/validation sidecars.

The synthetic integration test checks unsorted hits, duplicate maxima, original vector
indices, valid count0, raw32767, missing planes, retained overflow/records, fixed
original origins and one selected XY point per valid record. The run1172 audit also
compares every selected maximum/index to the original saved record arrays.


### All Jet channels and missing-X/Y diagnostics

```bash
./build/survey_jet_channels config/drift_chambers.json \
  ../goto/output/001172/rayraw1_run001172.tree.root \
  ../goto/output/001172/rayraw2_run001172.tree.root \
  output/jet_all_records/001172/diagnostics/jet_channel_survey
```

Implementation: `src/analysis/diagnostics/SurveyJetChannels.cc`; standalone C++ diagnostic,
not an `./artbl --analysis` name. Reads `tdc`, `planes`, and `channel_survey` from the
JSON. Input streams are processed independently even if record counts/event sequences
differ. All128 encoded channel IDs are counted, with plots for at least ch0..31 and
any higher observed IDs. There is no physical-event selection, stamp requirement,
TDC gate, overflow rejection or modulo unwrapping. Units remain0.625ns/count.
For each channel/record, leading multiplicity includes zero, and the numerically
largest leading TDC is selected (ties retain the first original vector index).
The >=16-hit fraction is reported per all records and per records with a hit; it is
an at-capacity indicator, not proof that this channel caused the record overflow.

Reference X/Y channels come from `planes` (currently25/13). The exclusive categories
are `xy_present`, `x_missing_only`, `y_missing_only`, and `xy_missing`; missing means
**no leading hit anywhere in the record**, independently of trailing presence.
Inclusive `x_missing_any`/`y_missing_any` also include `xy_missing`. For every group,
leading, trailing, either-edge and >=16-hit presence of every channel is counted using
the group's record count as denominator. `other_channels_have_leading` excludes
ch25/13. Upstream alternate X/Y groups use the reference-code candidates, excluding
the reference channel itself. They are hypotheses only; no downstream grouping is
assumed. Presence alone does not establish a corresponding physical track.

Maxima are correlated with each reference **within the same record only**, conditional
on both channels having a leading hit. The plotted difference is
`(max_count_channel-max_count_reference)*tick`, not an absolute global hit timestamp.
Pearson/mean/std use all pairs, including full-range tails. Correlation bin width is
configured in counts; displayed difference ranges and the maximum-TDC overview range
do not reject hits.

Outputs:
- `jet_channel_survey.root`: maximum TDC count/ns histograms, multiplicity distributions,
  reference correlations/differences, conditional presence matrices, and full-record
  audit trees with128-element leading/trailing counts, maxima and original indices.
- `channel_summary.tsv`, `multiplicity.tsv`, `correlations.tsv`,
  `conditional_presence.tsv`, `missing_xy_summary.tsv`, `summary.json`, `config_used.json`.
- `rayraw{1,2}_occupancy`, conditional leading/any-edge/capacity percentage PNG/PDF maps,
  multi-page `rayraw{1,2}_maximum_tdc_ns.pdf`, per-channel maximum/multiplicity plots,
  and four-panel correlation/difference plots. White zero-content map cells mean0%;
  a reserved top row holds the legend. Empty-denominator groups have no estimated rate.
- `--no-plots` preserves ROOT/tables but skips image generation.

The synthetic integration test includes independently sized streams, stamp absence,
leading-only/trailing-only/empty records, valid zero/high encoded counts, unsorted
maxima, a channel above31,16-hit saturation and conditional-group denominators.


### 入力モード統一に伴うジョブ実行の変更

`run_adc_pair_efficiency_scan.sh` は物理イベントを事前に作成してから投入します。スクリプト内の選別ありbaseline・ペア和には `--from-events` を指定し、選別なしbaselineには指定しません。`run_adc_threshold_scan.sh` の閾値効率も `--from-events` を指定します。既存スキャンのruntimeコピーや出力ROOTは変更しません。

入力モードの検証は `src/driver/Configuration.cc` の `analysesForMode`、ADC sourceの自動決定・矛盾検証は `src/driver/Arguments.cc`、実行と `analysis_input.json` の保存は `src/driver/Execute.cc` にあります。解析式・fit関数・JSONの数値設定・既存ROOTは変更していません。


### run1172でのMCP・finger多重ヒット条件の比較（2026-12-12）

入力は `output/decoded/001172/run001172.root` と `rayraw0_run001172.tree.root`。全条件で同じオフセット推定・補正後±10 ns・MCP 100 nsを使用し、Jetを要求せずイベントビルドのみ比較しました。変更前のビルダー実行ファイルも保存して対照に使いました。

| 条件 | 採用イベント | 旧条件からの減少 |
| --- | ---: | ---: |
| 旧条件：MCP先頭のみ採用・finger最近傍 | 19,548 | 0 |
| MCP近接群を全員除外のみ追加 | 19,317 | 231 |
| finger窓内複数ヒット除外のみ追加 | 19,548 | 0 |
| 両条件を追加（新しい既定） | 19,317 | 231（約1.18%） |

新しいイベントROOTは `output/event_multihit_check/001172/events/physics/events.root`、比較表は同じrunフォルダの `comparison.tsv` / `comparison.json` です。今回のrunでは全MCP候補についてfinger±10 ns窓内に複数leadingのあるケースは0件でした。全MCP 104,648ヒットのうち1,703ヒットが近接群に属し、その中で旧条件で採用されていた231件が除外されました。従来の `output/001172` と既存の解析結果は再生成していません。


### MCP前後1 µsのIsolation条件による閾値効率マップ

2026-12-13のスキャンは `output/mcp_isolation_1us/` に保存します。1052〜1172の115 runを対象に、全MCP leadingに対して前後1000 ns以内の他MCPがある候補を両方とも除外し、オフセット補正後±10 nsのLR ch0・ch1を各1ヒット必須として再構築します。run1172は同条件で作成・検証済みの19,315イベントを再利用します。位置表は既存の `efficiency_scan_1052_1172.tsv` と `efficiency_scan_ac60_edges.tsv` をコピーし、再取得や座標変更は行っていません。

実行制御は `scripts/run_adc_isolation_scan.sh`、完了後の監査・マップ生成は `scripts/finish_adc_isolation_scan.sh` です。実際のジョブは同じスクリプトを含む `threshold_method/runtime/` の固定コピーを使用します。LSFのqueue aへ4ワーカー（job 69981474）、完了後の監査・マップへjob 69982483を投入しました。

`threshold_method/build_arguments.txt` がbuilderの実行引数です。`--mcppmt-veto-ns 1000 --mcppmt-veto-policy reject_all --coincidence-window-ns 10 --finger-hit-policy single` を明示し、`input_manifest.tsv` の既存decoded ROOTからイベントを作ります。builderはframework JSONを読みません。ADC処理は `threshold_method/analysis.json`（`config/analysis_adc_threshold.json` のコピー）を読み、物理イベントのbaseline5点和と固定pedestalの99.865%分位点による効率を計算します。pedestal1173の形状・P・run1172のCを `reference/calibration_pairs_1172.root` に固定し、156/192 ADCの閾値を全runで共用します。分母はADCの欠損・窓外も含む全物理イベントです。

```bash
# ワーカー1本、または指定runの再実行。完了済みは保存ハッシュを確認してスキップ。
bash scripts/run_adc_isolation_scan.sh output/mcp_isolation_1us 1 4
bash scripts/run_adc_isolation_scan.sh output/mcp_isolation_1us --run 1052
# 全115 run完了後の監査・マップ再生成。
bash scripts/finish_adc_isolation_scan.sh output/mcp_isolation_1us
```

`threshold_method/runtime/AuditIsolationScan.cc` はイベントROOTのIsolation/finger条件、分母、ADC sample窓、固定P/Cを検証します。元pedestalペア値をソートして分位点の属する幅2 ADCのbin上端を独立に再計算し、各runのbaseline値から信号数・効率・二項統計誤差も再計算します。監査を通った全runだけを既存の `finish_adc_threshold_scan.sh` で集約します。反復座標は分子・分母を合算します。

図は `threshold_method/maps_all/` と `threshold_method/maps_ac60_edges/`、監査表は `threshold_method/audit/run_results.tsv`、集計は `threshold_method/threshold_results.tsv` です。どちらのマップもx・yを−4〜4 cmに揃え、統計誤差を表示します。辺を含む選択は61 run／60地点です。全runの選別後イベント・baseline ROOT・効率ROOT・線形/対数分布を保存します。

run1172の現行Isolationイベントでの補正QTC–QTC相関は、`001172/tof_qtc_sums/qtc_qtc/` に全10組のPNG/PDF/ROOTを保存しています。TOFは固定倍率で両端を足し、MCP-PMTは単独QTCです。`qtc_qtc_all.png/pdf/root` は既存10組のヒストグラムをそのまま並べた一覧で、ビンやカットは変更しません。再作成マクロは `threshold_method/runtime/PlotQtcQtcOverview.C` です。


### 同じTOFシンチのPMT1–PMT2 QTC相関

`qtc_pair_sums` は、ピーク合わせの加算分布に加え、同じシンチの両端について補正前のQTC–QTCヒストグラムを出力します。横軸はPMT1、縦軸はPMT2の生QTC [ns]。同じ保存済み物理イベント内で、比較する両QTCが存在し、有限かつ0より大きい場合だけFillします。TOFのTDC・ADC・別の検出器のQTCは追加要求しません。倍率はこの二次元分布には掛けません。

```bash
./artbl 1172 --from-events --analysis qtc_pair_sums --output-dir output/event_multihit_check
```

対応はイベントROOTの `channel_map` から取得します。標準配線では、TOF 1st 40 mmがHR ch9×10、1st 50 mmがch11×12、2nd 50 mmがch13×14、1st 120 mmがch16×17です。

出力は `qtc_pair_sums/pmt_qtc_qtc_all.png/pdf`（4台まとめ）、`<detector>__pmt_qtc_qtc.png/pdf`（各台）、それぞれの `_logz` 版です。`qtc_pair_sums.root` に同名のTH2Dを保存し、`pmt_qtc_qtc_summary.tsv` に件数・ch・bin幅・相関係数を記録します。既定bin幅は両軸2 nsで、`--qtc-bin-width` で変更できます。`--hist-x-range`・`--hist-y-range`・`--hist-bin-width`・`--hist-y-bin-width` など共通の表示引数も使えます。各軸の全測定範囲を保持し、画像の右上にEntries・StdDev X/Yを表示します。fitは行いません。

実装は `src/analysis/AnalyzeQtcPairSums.cc` の `pmtCorrelation` / `drawPmtCorrelation` です。`config/analysis.json` の `qtc_pair_sums.fixed_scales` は従来の加算分布の倍率として引き続き使い、この未補正QTC–QTC分布は倍率に依存しません。追加のJSONキーはありません。

異なるTOF同士のPMT1同士・PMT2同士（および各PMTとMCP）の比較は、既存の `--analysis tof_pairs` が `tof_pairs/<detectorA>__<detectorB>__qtc_qtc.png/pdf` に出力します。同じシンチ内の両端比較とは別の図です。


### 個別PMTのQTC–QTC相関（物理イベント）

`tof_qtc_sums` には、従来の補正QTC和10組に加えて、個別PMTの未補正QTC相関を追加しています。`src/analysis/common/EventPmtQtcCorrelations.h` が、イベントROOTの `channel_map` から配線を読み、同じTOFのPMT1対2を4組、異なるTOFの同じPMT番号同士を12組、各PMT対MCP-PMTを8組作ります。両方のQTCが存在し、有限かつ正の場合だけ、同じevent entryの値をFillします。他のPMTやTOFの追加カット、倍率補正、fitは行いません。event_numberの重複があっても異なるentryは別イベントとして扱います。

```bash
./artbl 1172 --from-events --analysis tof_qtc_sums --output-dir output/mcp_isolation_1us
# 個別PMTの24図だけ再作成（イベントの再ビルド・fitはしない）
env LD_LIBRARY_PATH=/sw/packages/root/6.32.04/lib ./build/analyze_event_qtc_tof \
  output/mcp_isolation_1us/001172/events/physics/events.root \
  output/mcp_isolation_1us/001172/tof_qtc_sums --pmt-qtc-only
```

通常のartbl実行では `config/framework.json` と `config/analysis.json` を読みます。個別PMT専用コマンドはJSON・スケール表を読まず、指定したイベントROOTだけを使います。出力は `tof_qtc_sums/qtc_qtc_pmts/` で、`within_tof_all.png/pdf` が同じTOF内4組、`between_tof_same_pmt_all.png/pdf` が異なるTOF同士12組、`pmt_mcppmt_all.png/pdf` がMCPとの8組です。24組それぞれのPNG/PDF、`qtc_qtc_pmts.root`（TH2D・照合したevent entryと生QTC・build設定）、件数表 `summary.tsv` も保存します。

### イベント選別なしの個別PMT QTC–QTC相関

```bash
./artbl 1172 --analysis pmt_qtc_qtc --decoded-dir output/decoded \
  --output-dir output/qtc_unselected
```

`--from-events` は付けません。`src/analysis/diagnostics/PlotPmtQtcQtc.cc` がdecoded AMANEQのHR QTC leadingを直接読みます。MCP TDC・LR finger・Isolation・物理イベントROOT・ADCを要求せず、物理イベントも作りません。TOF内4組、異なるTOFの同じPMT番号12組、各PMT対MCP QTC8組の計24組を作ります。配線はevent builderと共通の `src/eventbuild/DetectorMapping.h`（`hrNames`）です。

相関を作るための2ch間の時刻照合だけを行います。各組の横軸chの全leadingに対し、縦軸chの最近傍を生時刻の±1000 nsで探し、横軸時刻−縦軸時刻の平均を縦軸chのoffsetにします。そのoffsetを加えた縦軸時刻が横軸時刻の±10 ns以内にある最近傍を採用し、両方のpacked TOTが正の場合だけ、各TOT/1024をQTC [ns]としてFillします。倍率補正・pedestal補正・fitは行いません。物理イベント条件による選別なしでも、比較する2本のQTCの存在とこの時刻照合は必要です。診断解析なので照合相手の再利用を許し、実際の再利用件数を表に記録します。raw ROOTの同じentryは物理イベントを意味しないため、entry番号では照合しません。

設定は `config/analysis.json` の `pmt_qtc_qtc.arguments` です。既定値は `--window-ns 10 --calibration-window-ns 1000 --bin-width 2`。省略された同セクションには同じ既定値を補います。`config/framework.json` は入力・出力などの共通設定として読みます。ドライバの登録とコマンド生成は `Configuration.cc` / `AnalysisPlan.cc` です。通常の `--hist-x-range` / `--hist-y-range` / `--hist-bin-width` / `--hist-y-bin-width` も利用できます。既存の物理イベント用 `qtc_pair_sums`・`tof_qtc_sums` は従来どおり `--from-events` が必要です。

出力は `output/qtc_unselected/001172/diagnostics/pmt_qtc_qtc/`。`within_tof_all` がTOF内4組、`between_tof_same_pmt_all` がTOF間12組、`pmt_mcppmt_all` がMCPとの8組です。各図はPNG/PDF、対数版は `_logz` 付きです。ROOTには24組のTH2D・照合後の時刻差・offset等の設定・照合元のentry/hit番号とQTCを保存し、`summary.tsv` に元ヒット数・offset・照合数・正QTCペア数・再利用数を記録します。図のEntriesは物理イベント数ではなく照合されたQTCペア数です。

run1172では同じTOF内の正QTCペア数が40mm=179243、1st50mm=206475、2nd50mm=202505、120mm=218372でした。全24組で照合相手の再利用は0件です。`pmt_qtc_unselected_integration` はMCP TDC・LR・RAYRAW・イベントROOTが存在しないfixtureで、異なるraw entry間の照合、offsetの符号、欠損・0 QTC・窓外ヒット・trailing除外・全24組を検証します。

### run1172の個別PMT相関：TOF各端のQTC < 1.6 MIP

```bash
./artbl 1172 --analysis pmt_qtc_qtc --decoded-dir output/decoded \
  --analysis-config config/analysis_qtc_1172_mip16.json \
  --output-dir output/qtc_unselected_mip16
```

直前の「イベント選別なし」の生QTCヒット照合を維持し、比較する各TOF PMTについて `0 < QTC < 1.6 * MPV_ch` を要求します。`MPV_ch` は `output/mcp_isolation_1us/001172/qtc_landau/qtc_landau.root` の単一Landau fit（±1 µs Isolationの物理イベントから得た既存fit）のphysical MPVです。未選別分布へのfitのやり直しは行いません。HR ch9/10/11/12/13/14/16/17にそれぞれ適用し、MCP QTC ch18は上限なしです。比較していないchのQTCは要求しません。上限と同じ値も除外し、カットなし全ヒットで決めた時刻offset・±10 nsの照合を変えません。軸は補正前QTC [ns]、bin幅2 nsで、軸範囲はカットなしと同じです。赤い破線が1.6 MIP上限です。

実装は `src/analysis/diagnostics/PlotPmtQtcQtc.cc` の `--mip-fit-root` / `--max-mip`。2引数は同時指定が必要で、省略時は従来どおり上限なしです。単一Landau fitの収束・共分散・正のMPVを8chで確認し、不備があれば解析前にエラーにします。設定は `config/analysis_qtc_1172_mip16.json` の `pmt_qtc_qtc.arguments`（共通入力設定は `config/framework.json`）です。既定の `config/analysis.json` にはMIPカットを加えていません。

出力は `output/qtc_unselected_mip16/001172/diagnostics/pmt_qtc_qtc/`。全24組の線形/対数PNG/PDFとROOTを保存します。`mip_cuts.tsv` は各chのMPVと上限、`summary.tsv` は正QTCペア数・MIP除外数・採用ペア数を記録します。ROOTにも参照fitパス、fit元イベントパス、MPV・上限・カット定義を保存します。TOF内4組の採用ペア数は139521 / 161320 / 150960 / 164936です。

統合テストは既存の未選別モードに加え、1.6 MIP上限と等しいQTCの除外、比較していないchへのカットの非適用、MCPにLandau fitも上限も不要なことを確認します。実runの追加監査は `output/qtc_unselected_mip16/001172/ValidateMipCut.C` で、カット前ROOTのペアごとのentry/hit番号から対象行だけを独立に抽出し、全24組の出力行・QTC・時刻差・ヒストグラム件数と照合します。

### 同じ1.6 MIPカットを現在の物理イベントにも適用

```bash
./artbl 1172 --from-events --analysis pmt_qtc_qtc \
  --analysis-config config/analysis_qtc_1172_mip16.json \
  --output-dir output/mcp_isolation_1us
```

`pmt_qtc_qtc` は `--from-events` の有無で入力を切り替えます。付けると指定出力runの `events/physics/events.root` だけを読み、保存済みの同じevent entry内のQTCを使います。decodedデータ・RAYRAW・inputs.jsonを要求せず、再イベントビルド・追加の時刻照合はしません。run1172の現在の入力はMCP前後1 µs Isolationの19315物理イベントです。比較する両QTCが正で、TOF PMTのQTCが各chのLandau MPVの1.6倍未満の場合にFillします。MCP QTCは上限なし、比較していないchには追加条件なしです。MPV参照先とカット定義は未選別版と同じです。

`src/driver/Configuration.cc` / `Execute.cc` が入力を切り替え、物理イベント版は `AnalyzeEventQtcTof.cc --pmt-qtc-only` → `common/EventPmtQtcCorrelations.h` を呼びます。保存済み単一Landau fitの検証・MPV読込は `common/LandauMipCut.h` にまとめ、未選別版とも共用します。設定は同じ `config/analysis_qtc_1172_mip16.json` の `pmt_qtc_qtc.arguments`。`--bin-width`・MIP設定・`--no-plots` を物理版に渡し、生ヒット照合用の `--window-ns` / `--calibration-window-ns` は使用しません。共通設定は `config/framework.json` です。MIP引数を省けば物理イベント版も上限なしになります。

MIPカットありの出力は `output/mcp_isolation_1us/001172/pmt_qtc_qtc_mip_cut/qtc_qtc_pmts/`、MIPカットなしは `001172/pmt_qtc_qtc/qtc_qtc_pmts/` です。24組のPNG/PDFと各グループ一覧を線形・対数（`_logz`）で保存します。`summary.tsv` は全物理イベント数、各図のカット前正QTC件数、カット除外件数、採用件数です。ROOTに元event entry/event_number/QTCとbuild_config、MPV・上限・参照fit情報も保存します。`tof_qtc_sums` の他の図にはこのカットを暗黙に掛けません。

run1172の物理イベント版では、TOF内4組のカット前→後が18932→14908、19269→14853、19210→14028、18942→14092でした。`pmt_qtc_qtc_mip_cut/ValidatePhysicsMipCut.C` がカット前の全24組のevent entry/event_number/QTCから独立に1.6 MIP未満の部分集合を取り、出力行・ヒストグラム件数と一致することを確認します。物理イベント・未選別入力の統合テストとドライバ設定・実行テストも通過しています。

### 現在の物理イベントでの個別PMT TOF–QTC：1.6 MIP上限

```bash
./artbl 1172 --from-events --analysis tof_pairs \
  --config config/framework_qtc_1172_mip16.json \
  --analysis-config config/analysis_qtc_1172_mip16.json \
  --output-dir output/mcp_isolation_1us_mip16
```

既存の `src/analysis/AnalyzeTofPairs.cc` を使用し、解析アルゴリズムは変更していません。**この解析のカット設定は `--config` 側**の `config/framework_qtc_1172_mip16.json` → `tof_pairs.qtc_cuts_ns` です。run1172の保存済Landau MPVの1.6倍を8個のTOF PMTごとのns上限に書き込んでいます（上限除外）。正QTCを要求し、MCP QTCは上限なしです。`pair_qtc_cuts_ns` とregionsは空です。`--analysis-config` は共通のヒストグラム出力などの設定を読みますが、その `pmt_qtc_qtc.arguments` は `tof_pairs` には適用されません。

`output/mcp_isolation_1us_mip16/001172/events/physics/events.root` は、元の `output/mcp_isolation_1us/001172/events/physics/events.root` を指すシンボリックリンクです。現在の19315イベントをそのまま使用し、イベント再ビルド・イベントファイルの変更はありません。入力SHA256を `tof_qtc_setup.json` に保存し、実行後も同一であることを確認しています。

TOFはoffset補正後の `stop mean(hr_dt_ns) - start mean(hr_dt_ns)`。二端読みTOFは両TDCが必要です。全10検出器組について各PMTの個別QTCを横軸にし、カット後は**その組に属する全TOF PMT**を1.6 MIP未満、MCPを含む全参加QTCを正として選びます。他の検出器は要求しません。したがってQTC–QTCの「描いている2本だけのカット」より、TOF–QTCの採用数が少なくなる場合があります。QTCは倍率補正前のns、横軸0–800 ns（bin幅2 ns）、縦軸−10–10 nsです。

出力は `output/mcp_isolation_1us_mip16/001172/tof_pairs/`。`tof_qtc_all_before_fit.pdf` は10組の分布のみをまとめた10ページ、`tof_qtc_all_fit_overlay.pdf` はfitを重ねた10ページです。各ページの左はQTCカット前、右は1.6 MIPカット後で、赤破線は各PMTのQTC上限です。個別の図は `<det1>__<det2>__qtc_tof_before_fit.png/pdf` と `...after_fit.png/pdf`。fitは従来の `a+b/sqrt(QTC-pedestal)` の3パラメータです。カット後の36系列のうち31系列はfit_failedで、有効なfitとして採用していません（詳細は `fit_results.tsv`）。分布・採用数はfitの成功に依存しません。

`output/mcp_isolation_1us_mip16/001172/ValidateTofQtc.C` が元の物理イベントとLandau MPVから全10組のカット条件を独立に再計算し、TOFヒストグラムおよび36個のカット後TOF–QTCヒストグラムのEntries、集計表と一致することを確認します。図のEntriesは各組でカットを通った物理イベント数です。

### run1172の補正PMT和TOF–QTC：両方高MIPだけ除外する閾値比較

```bash
# 既存の現在イベントを用い、7条件をすべて実行
bash scripts/run_qtc_mip_scan.sh 1172 output/mcp_isolation_1us
# PMT和を基準に、2台とも1.6 MIP以上の場合だけ除外する例
./artbl 1172 --from-events --analysis tof_qtc_sums \
  --analysis-config config/analysis_qtc_sums_reject_both_high_sum_mip1p6.json \
  --output-dir output/mcp_isolation_1us
```

全条件でMCP前後1 µs Isolationの同じ19315物理イベントを再利用します。TOFの横軸は `Qsum = Q1 + C*Q2`、MCP-PMTは単独QTC。Cは `config/qtc_pair_scales_001172.tsv` に固定、各PMTの1 MIPは `output/mcp_isolation_1us/001172/qtc_landau/qtc_landau.root` の保存済単一Landauのphysical MPVを使います。フィットのやり直しやpedestal減算はありません。TOFは既存どおりoffset補正後の両端平均TDCの差です。

`config/analysis_qtc_sums_*.json` の **`detector_correlations.mip_selection`** がこの解析の設定です。共通設定は既定の `config/framework.json`。`tof_pairs.qtc_cuts_ns` や `pmt_qtc_qtc.arguments` のカットを `tof_qtc_sums` に暗黙に適用しません。追加の設定は次のとおりです。

| キー | 意味 |
|---|---|
| `policy: none` | 従来のカットなし。`threshold` / `fit_root` はnull |
| `policy: each_end_below` | 参加する全TOF PMTを個別に `Q < threshold*MPV` とする。MCPを含め参加QTCは正、MCPに上限なし |
| `policy: reject_both_high` | TOF–TOF組において2台とも高MIPなら除外。片方だけ高いイベントは残す。TOF–MCP組は変更しない |
| `basis: both_ends` | 各TOFが高MIPである条件は、両端PMTがそれぞれ `Q >= threshold*MPV`。2台で計4本すべて高いときだけ除外 |
| `basis: sum` | 各TOFが高MIPである条件は、`Qsum >= threshold*(MPV1+C*MPV2)`。つまり補正PMT和を `MPV1+C*MPV2` で割った値で判定 |
| `threshold` / `fit_root` | 1.6 / 2.0 / 3.0 MIPと保存済Landau ROOT。カット有効時は両方必須 |

2種類の高MIP判定は、それぞれ1.6・2.0・3.0 MIPで実行します。それに従来の各PMT1.6 MIP上限を加えた計7条件です。閾値と等しい値も高MIPに含めます。TOF–TOFの両方高MIP判定では、両方のQTC和を測定できる（全4 PMTが存在して正である）イベントを判定対象とします。欠損・0 QTCで判定できないものは `missing_for_mip_cut` に、閾値による除外は `rejected_mip` に別々に記録します。他の検出器への条件は追加しません。MCPは高MIPと判定せず、TOF–MCPの各曲線はカットなしと同じイベントを使います。

実装は `src/analysis/AnalyzeEventQtcTof.cc`、fit結果とパネル出力は `common/DetectorQtcPanels.h`、JSON検証・引数生成は `src/driver/Configuration.cc` / `Execute.cc`。単体コマンドでは `--mip-fit-root FILE --max-mip 1.6 --detector-mip-policy reject_both_high --detector-mip-basis sum` などを指定します。`common/LandauMipCut.h` が保存済fitとMPVの妥当性を確認します。`--pmt-qtc-only` の従来の個別PMTモードはそのままです。

出力フォルダはrun出力内の `tof_qtc_sums_each_end_below_mip1.6/` および `tof_qtc_sums_reject_both_high_{both_ends|sum}_mip{1.6|2.0|3.0}/`。各条件で全10組の二段パネル（各TOFは補正PMT和、MCPは単独。左は分布、右はfit重ね描き）・元event entry・QTC・TOF・profile・fit結果・採用数表を保存します。`mip_reference.tsv` に各PMTのMPV、固定C、補正和1 MIP基準を記録します。全条件の各組・各段のbinと軸はカット前に決めたものを共用します。

比較図は `output/mcp_isolation_1us/001172/qtc_mip_scan/`。`both_ends_threshold_comparison.pdf` / `sum_threshold_comparison.pdf` は、左からカットなし・1.6・2.0・3.0 MIP、上下は比較する2検出器です。各PDFは10ページ（全10組）。`_logz.pdf` は対数、`_zoom` 版はTOFの表示を±2 nsに拡大しただけでFill・採用数は同じです。TOF–TOFの比較用カットなし列も両方のQTC和が測定できる共通母集団に揃えています。MCP組の基準は変更しません。`tof_qtc_sums_each_end_below_mip1.6_all.pdf` は従来の各PMT上限で作ったPMT和の全10組、他の条件の `_all.pdf` も保存します。

`qtc_mip_scan/AuditMipScan.C` は元のイベントから独立に両判定を再計算し、カットなしも含む160 ROOTファイルのevent entry/event_number・QTC和・TOF・Entries・profile数・overflowと一致することを確認します。`audit_counts.tsv` / `selection_counts.tsv` が件数表。従来の各PMT1.6 MIPの採用数が前回の `tof_pairs` と全10組で一致すること、閾値を上げると採用数が減らないこと、PMT和判定の採用数が両端判定以下になることも確認しています。統合テストには、閾値と等しいケース、片方のTOFだけ高いケース、片端だけ非常に高くPMT和だけが閾値を超えるケース、欠損、MCPの除外、ch配線の入替えを含みます。

1st40mm対1st50mmでは、共通のQTC測定可能イベント18897件に対し、両端判定の採用数は1.6/2.0/3.0 MIPで16688/17395/18897件、PMT和判定は16632/17187/18896件でした。7条件の140本のfitのうち12本はfit_failedで、有効なfitとして扱っていません（`fit_status_counts.tsv`）。分布・イベント選択・検証はfitの成否に依存しません。

### 相手側QTCを100 ns刻みで制限したTOF–QTC（run1172）

```bash
bash scripts/run_qtc_tof_slices.sh 1172 100
```

実装は `src/analysis/diagnostics/PlotQtcTofSlices.C`、起動は上記Bashスクリプトです。**JSONは読みません**。既存の `output/mcp_isolation_1us/001172/tof_qtc_sums/qtc_qtc/tof_1st_40mm__mcppmt__qtc_qtc.root` の `events` を読みます。この入力には現在の物理イベント選別、run1172固定倍率による40mmのQTC和、offset補正後TOFが保存されています。イベント再ビルド・再fit・追加のMIPカットは行いません。40mmを横軸にする場合はMCPのQTC、MCPを横軸にする場合は40mmのQTC和を `100*k <= QTC < 100*(k+1)` nsで制限します。両方の正QTCが測定できる共通18796イベントが母集団です。TOFの符号は `MCP時刻 − 40mm両端平均時刻`。

出力は `output/mcp_isolation_1us/001172/qtc_mip_scan/other_qtc_100ns/tof_1st_40mm__mcppmt/`。`tof_1st_40mm_gated_by_mcppmt_*` と `mcppmt_gated_by_tof_1st_40mm_*` の2方向を保存します。`_full.pdf` はTOF表示±10 ns、`_zoom.pdf` は±2 nsで、`_logz` は色のみ対数表示です。各ページに共通母集団と最大5区間を並べ、区間別PNG/PDFも保存します。TOF表示範囲でイベントをカットしません。`summary.tsv` に区間と件数、`qtc_tof_slices.root` に全ヒストグラム・元event entry/event_number・区間・QTC・TOFを保存します。

`AuditQtcSlices.C` / `audit.log` は出力フォルダ内の検証記録です。元18796件が各方向で重複・欠落なく分割され、全20区間の全bin（underflow/overflow含む）が元ROOTのイベント値と一致することを確認しています。

### 未選別の各ch QTC一次元分布（run1172）

```bash
./artbl 1172 --analysis rate_qtc --decoded-dir output/decoded \
  --output-dir output/qtc_unselected \
  --analysis-config config/analysis_qtc_unselected_1d.json
# QTC用9chの一覧・検出器名付き個別図を作る（同じヒストグラムの表示）
env LD_LIBRARY_PATH=/sw/packages/root/6.32.04/lib \
  /sw/packages/root/6.32.04/bin/root -l -b -q \
  'src/analysis/diagnostics/PlotQtcPmts.C("output/qtc_unselected/001172/diagnostics/hr/rate_qtc/hr_qtc.root","output/qtc_unselected/001172/qtc_pmts")'
```

**`--from-events` を付けません**。入力は `output/decoded/001172/run001172.root` の未選別AMANEQです。既存 `src/analysis/diagnostics/PlotHrRateQtc.cc` の `makeQtc()` が、HR/LR各32chについてleadingの正packed TOTを独立にFillします。HRは `tot/1024` ns、LRは `tot` ns。コインシデンス、finger/MCP条件、Isolation、MIPカット、倍率補正・fitはありません。0 TOTはQTC未測定として除外し、`qtc_summary.tsv` に `zero_tot` として数えます。Entriesは物理イベント数ではなく各chの測定可能QTCパルス数です。

追加設定は `config/analysis_qtc_unselected_1d.json` → `rate_qtc`（mode=qtc、boards=hr/lr、packed TOT）と `histogram_output`（表示0–800 ns、bin幅2 ns）。共通の `config/framework.json` もドライバが読みますが、物理イベントをビルド・選別しません。QTCヒストグラム自体は0–65536 nsを2 ns幅で保存しており、表示外も含めてFillします。最大許容幅65536 nsはHR/LRのpacked TOTの全有効範囲を覆うため、今回の集計に幅の上限カットはありません。

HR/LR全chは `output/qtc_unselected/001172/diagnostics/{hr,lr}/rate_qtc/`。各chの `<board>_qtc_ch<N>_detail.png/pdf` と `_log` 版、全ch一覧、`<board>_qtc.root`、個々のQTCと元entry/hitを記録した `qtc_values.tsv`、件数表 `qtc_summary.tsv` を保存します。

追加 `src/analysis/diagnostics/PlotQtcPmts.C` は上記HR ROOTのHR ch9–14,16–18（TOF8 PMT＋MCP）をコピーして表示します。JSONは読みません。再照合・再選別・再Fillはありません。出力 `output/qtc_unselected/001172/qtc_pmts/` の `qtc_pmts_all.pdf/png` と `_log` 版が9ch一覧、`qtc_hr_ch<N>.pdf/png` が個別図、`qtc_pmts.root` が全範囲の元binを保つヒストグラムです。右上にはEntriesと全分布のStdDevを表示します。

同出力の `AuditUnselectedQtc.C` / `audit.log` / `audit_counts.tsv` は、未選別AMANEQのbranchから独立に正TOTを抽出し、全64chとQTC用9chのEntries・全bin（flow含む）・0 TOT件数を確認した記録です。HR ch9/10/11/12/13/14/16/17/18のQTC件数は184832 / 182882 / 208938 / 210897 / 205624 / 207372 / 220381 / 221830 / 96242です。

### 相手側QTCの100 ns切り分けを全10検出器組に出力

```bash
bash scripts/run_qtc_tof_slices.sh 1172 100 all
# 1組だけを指定する例（第3引数を省略すると従来の40mm/MCP）
bash scripts/run_qtc_tof_slices.sh 1172 100 tof_1st_40mm__tof_1st_50mm
```

`scripts/run_qtc_tof_slices.sh` の第3引数 `all` は、TOF4台＋MCP-PMTの全10組を選びます。全入力ROOTがあることを最初に確認してから、同じ `src/analysis/diagnostics/PlotQtcTofSlices.C` を順番に呼びます。**JSONは参照しません**。入力はrun出力の既存 `tof_qtc_sums/qtc_qtc/<pair>__qtc_qtc.root`。現在の物理イベント選別、固定QTC倍率、offset補正後TOFを保持し、各組で両側の正QTCが測定できるイベントのみを共通母集団として使います。相手側QTCの `100*k <= QTC < 100*(k+1)` nsによる切り分けを両方向に出力します。新たなMIP・TOFカットやfitはありません。

全出力は `output/mcp_isolation_1us/001172/qtc_mip_scan/other_qtc_100ns/<pair>/`。各組で前述のPNG/PDF、ROOT、`summary.tsv` を保存します。親フォルダの `all_pairs_full.pdf` / `all_pairs_zoom.pdf` とそれぞれの `_logz.pdf` は、10組×両方向の一覧PDFを順にまとめたものです。`pairs_summary.tsv` に共通イベント数・各方向の区間数・各方向のPDFパスを記録します。全範囲版はTOF表示±10 ns、拡大版は±2 nsで、表示外もヒストグラムと件数に含みます。

親フォルダの `AuditAllQtcSlices.C` / `audit_all.log` / `audit_counts_all.tsv` は元ペアROOTから全10組を独立に照合した記録です。各元event entryが各方向に1回ずつ現れ、QTC・TOF・event_numberが一致し、100 ns区間に重複や欠落がなく、全ヒストグラムの各bin（flowを含む）が元イベントから計算した件数と一致することを確認します。

### 検出器QTC–QTCの通常色スケール版

`./artbl RUN --from-events --analysis tof_qtc_sums` の `tof_qtc_sums/qtc_qtc/` は、全10組について従来の対数PNG/PDFに加えて `<pair>__qtc_qtc_linear.png/pdf` を保存します。従来の接尾辞なしファイルは対数表示のままです。通常版は `SetLogz(false)`・色の最小値0、対数版は `SetLogz(true)`・最小値0.5で、同じヒストグラムを表示します。

変更箇所は `src/analysis/common/EventQtcCorrelations.h` → 新しい共通描画関数 `QtcCorrelationPlots.h::saveEventQtcCorrelationPlots()`。新規解析のROOTには両方のcanvasも保存します。解析条件は既定の `config/framework.json` と `config/analysis.json` → `detector_correlations`（QTC倍率・binなど）を参照し、色スケールのためのJSON設定は不要です。イベント採用・QTC加算・binの内容は共通です。

既存出力を再解析せず再描画する場合は次を実行します。この経路はJSONを参照せず、指定フォルダ内の `*__qtc_qtc.root` の `qtc_qtc` ヒストグラムを読み、入力ROOTを書き換えません。

```bash
env LD_LIBRARY_PATH=/sw/packages/root/6.32.04/lib \
  /sw/packages/root/6.32.04/bin/root -l -b -q \
  'src/analysis/diagnostics/PlotSavedQtcCorrelations.C("output/001172/tof_qtc_sums/qtc_qtc")'
```

run1172の `output/001172/tof_qtc_sums/qtc_qtc/` は全10組を再描画済みです。通常PNG/PDFの生成、従来の対数版の保持、入力10 ROOTファイルのSHA256が変わらないことを確認しています。

### Jet：未選別record内の全X hit × 全Y hitのXY分布（run1172）

```bash
./build/plot_jet_xy_centered config/drift_chambers.json \
  output/jet_all_records/001172/diagnostics/jet_tdc_peaks/jet_tdc_peaks.root \
  output/jet_all_records/001172/diagnostics/jet_xy_all_hit_combinations
```

X ch25とY ch13を固定し、**同じrecord内の全leading hitを直積**にします。XがNx本・YがNy本あれば、そのrecordからNx×Ny組をFillします。最大TDCを1つだけ選ぶ `jet_first_hit_centered` とは別の出力です。上流・下流は独立に処理し、MCP/fingerとのコインシデンス、物理イベント選別、stamp照合、overflowカットはありません。X/Y片方が欠損したrecordはXYにFillしませんが、全recordのauditに残します。

実装は既存 `src/analysis/diagnostics/PlotJetXYCentered.cc`。今回、入力ROOTの `selection_mode=all_records` を出力ROOT・凡例・件数表へ引き継ぐようにしました。従来の `matched_physics_events` と、modeメタデータがない旧選別済み入力にも対応します。入力内部の `rayrawN_selected_records` というtree名は旧来の名前ですが、この経路では全recordを含み、`event_number=-1` は物理イベントとの対応がないことを表します。

参照JSONは `config/drift_chambers.json` の `tdc`（0.625 ns/count）、`planes`（ch25/13・各面のドリフト速度）、`peak_centered_xy_plot`（bin幅64 count、coordinate_sign=-1、表示範囲）です。原点は入力の各面の**全leading hitのTDC分布の最大bin中心**。位置は `dt=(peak_count-TDC_count)*0.625 ns`、`x=vx*dt_x` / `y=vy*dt_y` で、mmは暫定位置です。最大TDCヒット分布のピークを使った従来の `jet_first_hit_centered` とは原点の定義も異なります。`analysis.json` / `framework.json` は参照しません。

出力 `jet_xy_all_hit_combinations/` の `jet_xy_centered_mm.pdf/png` は左右に上流・下流を並べた通常表示、`_logz` は対数表示です。ns版・上流/下流個別図・全binの `jet_xy_centered.root`・`summary.tsv` も保存します。mm表示は±80 mm、ns表示は±2000 nsですが、表示範囲外も全ヒストグラムとEntriesに含みます。凡例のEventsはX/Yが両方あるrecord数、Entriesは全hit組合せ数です。

run1172では、上流249155 record中239633 recordから4572752組、下流249153 record中178098 recordから25897038組でした。`AuditJetAllHitXY.C` / `audit.log` / `audit_counts.tsv` が元のRAYRAW1/2を独立に再読込し、全recordの元entry・X/Y hit数・Nx×Ny・overflow・原点ピーク・ns/mm全binを照合します。選別済み入力の既存 `jet_xy_centered_integration` も通過しています。

### 現在の1 µs IsolationイベントでのJet内部TDC分布（run1172）

```bash
./build/build_events 1172 --decoded-dir output/decoded \
  --output-dir output/mcp_isolation_1us_jet \
  --mcppmt-veto-ns 1000 --mcppmt-veto-policy reject_all \
  --finger-hit-policy single --coincidence-window-ns 10 \
  --jet-config config/drift_chambers.json
./build/plot_jet_tdc_peaks config/drift_chambers.json \
  output/mcp_isolation_1us_jet/001172/events/physics/events.root \
  output/mcp_isolation_1us_jet/001172/diagnostics/jet_tdc_peaks
```

既存 `build_events` / `PlotJetTdcPeaks.cc` を実行します。元の `output/mcp_isolation_1us/001172/events/physics/events.root` にはJet照合がないため、専用の別出力へ同条件でビルドします。MCP中心・前後1 µs内に別MCP leadingがあれば両方除外、offset補正後±10 ns内のLR ch0/ch1を各1 hit要求、ヒット再利用なしです。Jetは `config/drift_chambers.json` の `timestamp_match` に従い、MCPからoffset補正後±2000 ns内の最近傍未使用recordを各streamで照合します。Jet欠損は物理イベントを除外しません。このstandaloneビルドはCLIの物理条件を使い、`framework.json` / `analysis.json` は読みません。

ヒストグラムは同JSONの `tdc`・`planes`・`internal_tdc_plot` を参照し、上流/下流のch25(X)・ch13(Y)の**全leading hit**をFillします。横軸名は既存どおり `Elapsed record timestamp` ですが、値は内部common-stop TDCのencoded count（ns版は0.625倍）であり、run開始からのrecord stamp経過時間ではありません。bin幅16 count＝10 ns、表示0–11000 ns、overflow・複数hitを保持し、表示外もROOTとEntriesに残します。

`output/mcp_isolation_1us_jet/001172/diagnostics/jet_tdc_peaks/` の `jet_tdc_peaks_ns.pdf/png`、`_logy` 版が4面一覧です。上段が上流、下段が下流、左X・右Y。count版と各面の個別図、`jet_tdc_peaks.root` / `peaks.tsv` も保存します。

物理イベント19315件が元イベントと全件同じで、LR/HR hit・QTC・ADCサンプルも同一であることを確認しました。Jet照合は上流・下流とも19297 record。全leading hit件数は上流X149649、Y42818、下流X189186、Y256985です。`AuditCurrentJetPeaks.C` / `audit.log` / `audit_counts.tsv` がJet recordの非再利用・補正後時刻差・raw stamp・全hitと全count/ns binを元データと照合します。run出力の `validation.json` に再実行コマンドと確認内容を保存します。


### event ROOT：LR ch0〜47とDC内部TDC

`src/eventbuild/BuildEvents.cc` は既存LR配列を長さ48へ拡張し、`lr_has_hit[48]` を追加します。配列添字がそのままch番号です。

| ブランチ | 内容 |
| --- | --- |
| `lr_has_hit[48]` | 保存するleadingヒットの有無 |
| `lr_timestamp_ticks[48]` | 補正前の整数時刻（1 tick = 1/1024 ns） |
| `lr_entry[48]`, `lr_hit_index[48]` | 元AMANEQ ROOT内のentryとヒット添字 |
| `lr_raw_dt_ns[48]` | 生LR時刻 − MCP時刻。旧spanモードのch2のみイベント時刻基準 |
| `lr_dt_ns[48]` | オフセット補正後の差。ch2/L0は無補正 |

LR0/1のトリガー選別、LR2のL0照合は従来どおりです。**LR3〜47はイベントの採否には使いません**。各chについて全decoded MCP leadingの前後 `--hr-calibration-window-ns`（既定1000 ns）内の最近傍LRを取り、平均(MCP−LR)を加算オフセットとします。校正には同一ヒットの再利用を許します。補正後 `--lr-sync-window-ns`（省略時は `--hr-sync-window-ns` と同じ、既定±10 ns）内の最近傍leadingを1個保存し、`mcppmt_unique` では保存ヒットを再利用しません。旧 `coincidence_span` では追加chも再利用を許します。未照合chは `lr_has_hit=false`、時刻・entry=−1、差分=NaN。ヒット自体がない／校正ペアがないchのoffsetもNaNです。`channel_map` と `lr_sync_offsets` は48ch、`build_config` にschema version 2と追加chの照合定義を保存します。

DC内部TDCは新しい `src/eventbuild/JetTdcRecordReader.h` が、既存の `JetRecordMatcher` で選んだRAYRAW1/2のrecordを読み、全ch・複数hit・overflowを保持してコピーします。`jet1_` が上流、`jet2_` が下流です。

| ブランチ（`jet1_` / `jet2_` 共通） | 内容 |
| --- | --- |
| `*_event_number`, `*_overflow` | 元recordのイベント番号とoverflowフラグ |
| `*_tdc_lead_ch`, `*_tdc_lead` | 全leadingのch番号と生TDC count（並び順も保持） |
| `*_tdc_trail_ch`, `*_tdc_trail` | 全trailingのch番号と生TDC count |
| `*_tdc_lead_ns`, `*_tdc_trail_ns` | 各count × `tdc.nominal_tick_ns`（現在0.625 ns/count） |

内部TDCのns値はencoded common-stop値で、record stampやMCPとの時間差ではありません。ピーク差し引き・X/Y組合せ・位置再構成は行いません。DC未照合でも物理イベントを保持し、`jet_has_match=false`、DC event_number=−1、DCベクトルは空です。照合済みだが内部hitが空のrecordは `jet_has_match=true` で区別できます。入力ROOTのパスと設定JSON全文、換算係数 `jet_internal_tdc_tick_ns` も保存します。

参照するJSONは `config/drift_chambers.json` の `timestamp_match`（offset補正後±2 µs・record再利用なし）と `tdc.nominal_tick_ns` だけです。このビルドは `framework.json` / `analysis.json` を読みません。MCP/finger/追加LRの窓はCLIで指定します。通常の `./build/build_events RUN` も同じ新形式です。

run1172を現在の1 µs MCP isolation条件で作り直すコマンド：

```bash
./build/build_events 1172 --decoded-dir output/decoded \
  --output-dir output/mcp_isolation_1us_jet_extended \
  --mcppmt-veto-ns 1000 --mcppmt-veto-policy reject_all \
  --finger-hit-policy single --coincidence-window-ns 10 \
  --hr-sync-window-ns 10 --jet-config config/drift_chambers.json
```

出力は `output/mcp_isolation_1us_jet_extended/001172/events/physics/events.root`。物理イベントは19315件、DC照合は両streamとも19297件で、従来の `output/mcp_isolation_1us_jet/001172/` とイベントID・LR0〜2・HR・QTC・ADC・Jet record照合が全件同一です。DC全chのleading/trailing count・ns・record番号・overflowを元ROOTと全件照合済みです。run1172のdecoded AMANEQにはLR ch0/1/2しか入っておらず、ch3〜47は欠損として保存されています。存在するLR47を取り込む処理は合成データの実builder統合テストで確認します。

検証コード・結果は同runの `validation/AuditEventPayload.C` / `audit.log` / `lr_counts.tsv` / `dc_counts.tsv`。CMakeの `event_payload_integration` はLR47、空ch、最近傍補正、DCの全ch/leading/trailing/overflow、TDC端点0と32767、未照合・空recordのリセット、不正入力時の公開中止を実builder経由で確認します。`AnalyzeEfficiency.cc`、`AuditAdcPairEfficiencyScan.cc`、`PlotJetFingerTiming.cc`、`PlotMcppmtLrOffsets.cc` のLR配列長チェックも旧3ch・新48chの両方に対応しています。


run1299・1300のLR実データでも検証しています。両runにはLR ch16〜47が入っており、ch3〜15は空です。物理条件は前後1 µsのMCP isolation、補正後±10 nsのfinger各1 hit。DCのoffset・換算係数は既存 `config/drift_chambers.json` のままです。

| run | 物理イベント | DC照合（上流/下流） | LR47生leading数 | LR47保存イベント数（補正後±10 ns） |
| --- | ---: | ---: | ---: | ---: |
| 1299 | 16439 | 16439 / 16439 | 151021 | 167 |
| 1300 | 16914 | 16914 / 16914 | 155829 | 149 |

出力は `output/mcp_isolation_1us_jet_extended/001299/events/physics/events.root` と `001300/events/physics/events.root`。decodeは `output/decoded/001299`・`001300` に保存しています。上のビルドコマンドのrun番号を1299/1300に変更すれば再実行できます。

run1300はAMANEQの24-bit HBFがrun途中で折り返します。以前の生HBFをそのまま使う処理ではDC照合が112件（RAYRAW0は111件）しか得られなかったため、`BuildEvents.cc` は既存共通readerの `HbfEpoch::unwrap` を指定し、boardごとにHBFを連続化してから時刻順の選別・照合を行うようにしました。補正後は物理イベント数16914件のまま、DC・RAYRAW0とも16914件を照合します。`build_config.amaneq_hbf_epoch=unwrap_per_board_24bit` に記録します。LRオフセット診断 `PlotMcppmtLrOffsets.cc` もこのmetadataを読み、同じHBF基準を使います。旧metadataなしROOTは従来基準です。run1172の既存19315イベント・全hit/ADC/Jet照合は同一です。XY再構成はありません。

`tests/EventPayloadIntegration.cc` にHBF折り返し前後の合成AMANEQ・RAYRAWを追加し、LR47・DC・イベントの時刻と照合を実builderで検証します。runごとの `validation/audit.log` / `lr_counts.tsv` / `dc_counts.tsv` が実データの全件確認結果です。親フォルダの `AuditExtendedPayload.C(RUN)` は、全LRの元entry/hit、校正offset、追加LRの最近傍・非再利用・窓、MCP isolation/finger多重度、DCの元stamp/record番号/overflow/leading/trailing/count/nsを独立に照合します。`validation/events_before_hbf_unwrap.root` は折り返し補正前の確認用コピーです。


### 追加LRだけの照合窓を±50 nsで比較する

`src/eventbuild/BuildEvents.cc` に `--lr-sync-window-ns N` を追加しました。LR ch3〜47の最近傍照合だけを指定の半幅に変更します。オプション省略時は従来どおりHR照合窓を継承します。LR0/1のfinger窓、LR2/L0、HRの照合窓、MCP isolation、校正offset、DC照合は独立です。`build_config.lr_sync_window_ns` と `lr_supplementary_policy` に実際の窓を記録します。

run1299/1300の比較用コマンド：

```bash
for run in 1299 1300; do
  ./build/build_events "$run" --decoded-dir output/decoded \
    --output-dir output/mcp_isolation_1us_jet_lr50ns \
    --mcppmt-veto-ns 1000 --mcppmt-veto-policy reject_all \
    --finger-hit-policy single --coincidence-window-ns 10 \
    --hr-sync-window-ns 10 --lr-sync-window-ns 50 \
    --jet-config config/drift_chambers.json
done
```

追加LRの窓はCLIで指定し、JSONには新設定を追加しません。DCには従来と同じ `config/drift_chambers.json` を使い、`framework.json` / `analysis.json` は参照しません。

結果は `output/mcp_isolation_1us_jet_lr50ns/001299`・`001300` の `events/physics/events.root`。各runの `validation/lr_window_comparison.tsv` は、分母となる全物理イベント数、全48chの±10/±50 nsの照合件数・百分率・増加件数を記録します。`CompareLrWindows.C(RUN)` が物理イベントの全ID・時刻、全HR/ADC/DC、LR0〜2、校正offset、もともとの追加LR照合ヒットの保持を確認します。`AuditLr50Payload.C(RUN)` はさらにdecoded入力からLR最近傍・±50 ns・非再利用とDC全hitを独立に照合します。

`tests/EventPayloadIntegration.cc` は追加LRの補正後±50 nsの端点を採用し、±51 nsを除外するfixtureを実builderで確認します。同じ時刻差を持つHR ch9は従来の±10 nsで未照合のままであり、finger窓10 ns・HR窓10 ns・追加LR窓50 nsの独立性も保存metadataと合わせて検証します。

±50 ns版でも物理イベント数はrun1299が16439件、run1300が16914件で同一です。ch47の照合率はそれぞれ1.02%→27.48%（4517件）、0.88%→25.97%（4393件）になりました。両runとも比較・元decoded入力の全件照合が通過しています。
