# 液滴追跡の共通入出力と Python API

対象は GUI と同じ希薄な球形液滴の一方向連成追跡。静止メッシュ上で既存の運動方程式と sphereDrag を使います。蒸発・分裂・合体・気相へのフィードバック・乱流分散は含みません。[物理モデル](physics.md)と[検証結果](ai-ready-verification.md)を併せて確認してください。

## 最初の実行

リポジトリ直下で実行します。追跡・入力検証には NumPy と VTK を使える Python を選びます。Windows では `python` の部分を `& 'C:\Program Files\ParaView 6.2.1\bin\pvpython.exe' --disable-registry` などに置き換えられます。

```sh
python -m droplet_tracker capabilities
python -m droplet_tracker schema request
python -m droplet_tracker schema parameters --operation run
python -m droplet_tracker schema parameters --operation check
python examples/prepare_box.py droplet-results/demo
python -m droplet_tracker validate droplet-results/demo/validate.json --json
python -m droplet_tracker run droplet-results/demo/box.json --json
python -m droplet_tracker check droplet-results/demo/check.json --json
```

[生成スクリプト](../examples/prepare_box.py)は、このリポジトリのテスト用 2 セル一様流を新しいフォルダーに生成し、[計算用要求](../examples/box.json)と[変更範囲](../examples/study.json)を配置します。既存のフォルダーは使いません。基準実行の識別子は `box-01` と `r01` です。

次は円盤 B の流量を 0.002 から 0.003 g/s に変更します。基準計算を完了した直後に実行します。

```sh
python -m droplet_tracker run droplet-results/demo/variant.json --json --policy droplet-results/demo/study.json --parent droplet-results/demo/runs/r01 --reason "円盤流量の影響を確認" --set /parameters/sources/1/mass_rate/value=0.003
python droplet_app.py --results droplet-results/demo/runs
```

「保存結果」で `r02/result.drops` を選び、「保存結果を比較」の基準 A に `r01/result.drops` を選びます。1.25 s で出口 B の通過質量の差は約 +5×10⁻⁷ kg です。GUI から始める場合は[条件を保存して再実行する手順](gui.md#条件を外部で実行し結果を比較する)を使います。

## 契約と保存先

[共通ガイドの参照版](https://github.com/mmer547/authoring-guidelines/tree/5a2ca851d5a3de67c54099c089c34ef0fb13a89d)に合わせ、配布対象の共通スキーマ 8 点を [schemas](../droplet_tracker/schemas/) に同梱しました。[MIT ライセンス](../droplet_tracker/schemas/LICENSE.schemas.txt)を参照してください。液滴用 [parameters.schema.json](../droplet_tracker/schemas/parameters.schema.json) は本ツール独自の仕様です。前処理用 preprocessor-report は液滴追跡には適用しません。

| 対象 | 版 | 内容 |
|---|---|---|
| request / report / manifest | 1.0 | 要求、機械判定、履歴。tool は `openfoam-droplet-tracker` |
| capabilities / progress / evidence / intake_error | 1.1 | 機能照会、進捗、根拠、識別前エラー |
| parameters | parameters_version 1.0 | validate と run は tracking、check は検査対象と範囲 |
| .drops | 既存形式 | 原則単一入口は v2、複数・内部・個別 ID 付き領域は v3。旧結果も読取可能 |

JSON は UTF-8、重複キー・非有限値は不可。操作名と要求の operation を一致させます。パスは要求ファイル基準、API の通常の dict は作業ディレクトリ基準です。case_id は条件ごと、run_id と output_dir は操作ごとに新しくします。出力ディレクトリは排他作成し、空でも既存なら拒否します。探索内の ID は台帳で管理します。独立した出力先をまたぐ ID の一意性は呼出し側で管理してください。

### 追跡条件

| 項目 | 規則 |
|---|---|
| case_file / inlet / outlets | 再構築済みケースの名前付き .foam と境界名。出口は重複なしで 1 つ以上。内部投入だけで入口反発を使わない場合は inlet を null にできる |
| liquid_density_kg_m3 / gravity_m_s2 | 液体密度は必須かつ正。重力の既定は [0, 0, −9.81] m/s² |
| gas | policy は case_first。ケースの物性を優先し、欠けた量だけ fallback_density_kg_m3 と fallback_viscosity_pa_s から補う。動粘度指定時は補間後に密度と掛ける |
| time | start_s < end_s、dt_s と save_interval_s は正。injection_duration_s は 0 以上で追跡期間以内、流量指定時は正。保存は刻みの整数倍に切り上げて最終時刻を含む |
| sources | ID、表示名、形状、投入方式、粒径列の順序を保持。inlet / point / line / box / ring / disk / shell / sphere / rectangle。座標・半径・幅・高さは m、回転角は度。初速 velocity_m_s の省略は局所気流、[0,0,0] は静止 |
| sizes | diameter は value と unit（um または m）。同一領域内で異なる正の径。質量指定時の mass_percent 合計は 100±10⁻⁸ % |
| mode | count は整数 count が実滴数。mass は mass（g, kg）、rate は mass_rate（g/s, kg/s）を指定。代表追跡では各径に count が必要。track_all=true は count を省いて全滴を追跡 |
| seed | 省略は 42、0 は固定、null は自動生成。領域・径の順に 0 始まりの群番号を加算する。点投入は乱数不要 |
| tracking | 既定は vtk / start / curve。cell と parcel は事前の [exportCellPoint](cli.md#openfoam-の事前処理) が必要。parcel は固定場のみ、integrator と contact_path を禁止。通常・cell で midpoint と chord を選択可能 |
| sampling / wall | vtk の workers は 0（自動）または 1～16、cell_cache_size は 0 が自動。壁の既定は rebound、入口は escape。反発時の restitution と tangential_damping は 0～1、既定は 1 と 0。完全付着は stick |

GUI と同様、気体の物性、境界、時間範囲、内部投入点、壁との重なりなどを事前に調べます。validate では最初の場を読み、追跡中の全補間は実行しません。入力スキーマを通過しても、ケースや実効値の検査で拒否する場合があります。

従来の [track_particles.py](cli.md) は単一径、m 単位、点接触、液体密度既定 998.2 kg/m³、気体密度既定 1.204 kg/m³ です。CSV 座標投入、別の抗力、一定 τ、トレーサー、流量のみの出力、VTK/VTP は従来の引数を使います。引数エラーは従来どおり 2 です。GUI の通常モードは液滴半径を考慮するため、壁面接触時刻を従来 CLI と同一視できません。

## Python から繰り返す

次の例はリポジトリ直下から実行します。先の CLI 例とは別に `python examples/prepare_box.py droplet-results/api` で入力を準備してください。

```python
from pathlib import Path
from droplet_tracker import api

root = Path("droplet-results/api")
caps = api.capabilities()
schema = api.schema("parameters", operation="run")
base = api.load_request(root / "box.json")

def required(outcome):
    if outcome.exit_code != 0:
        raise RuntimeError(outcome.document)
    return outcome

required(api.validate(api.derive(base, operation="validate", run_id="v1", output_dir="runs/v1")))
first = required(api.run(base))
result = first.artifact("result")
summary = api.read_result(result)
print(api.balances(summary)["outlet:outletB"])
print(api.flow_rates(result, interval_s=0.3)["edges_s"])
audit = api.check_request(first.directory, scope="bundle", case_id="box-01",
                          run_id="c1", output_dir=root / "runs/c1")
required(api.check(audit))

study = api.open_study(root / "study.json", parent=first.directory)
for i, value in enumerate([0.0025, 0.003], 1):
    case = study.derive(base, case_id=f"disk-{i}", reason="円盤流量の影響",
                        overrides={"/parameters/sources/1/mass_rate/value": value})
    required(api.validate(study.request(case, operation="validate"), study=study))
    run = required(api.run(study.request(case, operation="run"), study=study))
    print(run.directory, run.document["metrics"]["outlet_1_kg"])
```

`api.load_request` は基準位置を保持します。読込不能なら `api.IntakeError.document` を参照します。実行時は `Outcome.document` が CLI と同じ判定文書、`directory` が確保できた実行先、`artifact(role)` が登録済みファイルです。`read_result` の section は summary / geometry が Python の値、particles / inventory が UTF-8 BOM 付き CSV の bytes、points / trails が従来のバイナリです。frame は 0 始まり、group は −1 で全群です。balances の既定は最終時刻、read_result の既定の frame は先頭です。

### 探索の許可と中断

人が基準実行とポリシーを選び、実行管理側が書換えから保護します。外部プログラムは capabilities と入力契約で操作を確認し、許可範囲は study.json の variables だけから読み取ります。通常の単発 run に探索制限は掛かりません。任意のコード実行やファイル変更を隔離する仕組みは提供しません。

- 変更候補は `/parameters/sources/N/mass/value`、`/parameters/sources/N/mass_rate/value`、`/parameters/time/dt_s`。N は 0 始まりで領域 ID も照合します。上書きは元の単位で指定し、制限は kg、kg/s、s の SI 値で指定します。直接編集した項目も実効条件の全差分で照合します。親の場と固定条件の変更を許しません。
- 例は基準計算を除き 2 条件、合計 3 回の run、同条件の再試行 1 回、初回予約から 300 s、同時 2 件、各 1 ワーカーです。validate はケース枠・同時数・経過時間を消費します。上限は追跡数 10,000、位置配列の概算 100,000,000 byte です。未圧縮の位置配列を 56 × 追跡数 × 保存回数で見積もり、メッシュや OS を含む実メモリ・実ディスクの上限は管理側で別に設定します。
- ポリシーファイルの隣の `.json.sqlite` 台帳で予約を直列化します。元ポリシー・親・条件と試行履歴を維持してください。強制終了した未確定の予約は人が状況を確認します。過去の履歴を消して上限を解除しないでください。
- `--retry-of 直前のrun_id` または API の `retry_of` は同条件で一時的な失敗（retryable が true）の場合だけです。新しい run_id と保存先が必要です。品質違反や中断を自動で繰り返しません。
- 期限は `--timeout 秒` または `timeout=`、API の停止は `cancel=threading.Event()` に渡したイベントの set、進捗は `progress=関数` で受け取ります。チェック地点で停止するため厳密な時刻での強制終了は保証しません。非対話 CLI の実行中は progress.json を参照し、最終判定には report.json とプロセス終了値を使います。

## 何を保存し、何を検査するか

| 実行フォルダーのファイル | 役割 |
|---|---|
| request.json / resolved_input.json | 受け取った要求の JSON 値と、変更を反映し単位・パス・既定値・乱数種を確定した入力。元のファイルの書式は保存しない |
| inputs.json / diagnostics.json | メッシュ・設定辞書・場・補間データの SHA-256、候補時刻、記録した補間対、物性の出典、環境、各群の実行記録。使用候補と実際の補間時刻を区別する |
| result.drops | 外形・粒子別終状態・保存位置・群別時系列。各ステップの全反発や出口通過位置は記録しない |
| quality.json | 終了時の群別・全体収支、壁面名別の付着、指示質量と丸め差、全保存時刻の最大残差。時刻別の値は .drops と inventory CSV にある |
| run.log / progress.json / issues.json | 実行ログ、更新中の段階・時間、エラー時の説明 |
| manifest.json / evidence.json | 実行時の版、環境、依存先、親条件・変更理由、検査と除外理由、静的成果物の相対パスとハッシュ |
| report.json | 最後に確定する機械判定。metrics の数値は value、単位は unit、出口名などは definition にある。outlet_0 は要求の最初の出口 |

report がない実行は保留します。ハッシュ対象は確定時に存在する要求・実効入力・入力一覧・診断・計算結果・品質・ログ・履歴・エラー記録です。report、evidence 自身、更新される progress は除外し、識別子・参照と判定を別途照合します。チェックサムの一致は保管者の身元や署名を保証しません。要求と結果には元の絶対パスやログが含まれるので共有前に確認してください。

- `check` の scope が `drops` なら対象ファイル単体で、`bundle` なら完了した run ディレクトリを対象にして履歴とハッシュも検査します。どちらも元ケースや NumPy、VTK は不要です。bundle が調べるのは保存された証拠です。現在の OpenFOAM 入力の照合は再現前の validate で行います。
- `run` は各群の粒子記録と保存時刻の収支を検算します。位置全件の再読込と SQLite の整合検査は check で行います。通常の GUI 表示時には多数のファイルのハッシュを再計算しません。
- 依存ファイルを複製せず 1 MiB ずつ読みます。費用は総バイト数に比例します。実行前後でファイル集合、サイズ、更新時刻を再確認します。計算中の上書きは禁止し、大規模なケースでは変更されない入力を用意してください。

### 再現と時間刻みの比較

次の例は基準ケースを維持したまま実行します。履歴の request を別のディレクトリから直接再実行すると相対パスや自動シードが変わる可能性があります。`replay_request` を使うと実効入力から要求を作成し、実行時に元の依存ファイルを再照合します。API の再現情報は dict の外にあるので、JSON として保存して CLI に渡す場合は `--replay-of 元の実行フォルダー` も指定します。

```python
for op, execute in [("validate", api.validate), ("run", api.run)]:
    req = api.replay_request(first.directory, operation=op, run_id="redo-"+op,
                             output_dir=root / "runs" / ("redo-"+op))
    required(execute(req))

fine = api.derive(base, case_id="fine", run_id="half", output_dir="runs/half")
fine["parameters"]["time"]["dt_s"] /= 2
refined = required(api.run(fine))
comparison = api.compare_steps(first.directory, refined.directory, limits={
    "changed_terminal_ids": 0, "max_event_delta_s": 1e-12, "max_fraction_delta_pp": 0})
print(comparison)
```

この許容差は一様流の例だけに適用します。比較は h と h/2 の組で、同じ場・環境・入力条件・投入点・時刻・ID が必要です。付着率と各出口通過率の差は群の投入数を分母とするパーセントポイント、残留差 active_delta_kg は kg、共通の壁面付着位置の最大距離 max_contact_delta_m は m です。限界は群ごとの絶対値に適用します。限界未指定、必須比較量の欠測は未評価です。必須違反があれば比較は failed です。元の report を書き換えません。時間刻みの影響を制約にする場合は呼出し側で比較を必須にしてください。

## 終了値と品質判定

標準出力は JSON 文書 1 件です。診断は stderr またはログです。受付前の破損・非対応版・識別不能では intake_error を返し、要求の出力先には書きません。有効な `--tracking-id` は受付エラーの照合に使えます。識別できた後は errors の code、path、hint、retryable を確認します。出力先を確保できない場合は標準出力を確認してください。

| 終了値 | 状態 | 意味 |
|---|---|---|
| 0 | completed | 指定操作を完了。validate の追跡品質は未評価 |
| 1 | rejected または intake_error | 入力・単位・出力先・許可範囲などを修正。実効入力確定前は manifest なし |
| 2 | completed | 必須品質違反。残る結果は診断用。収支が閉じても outside が 1 件以上なら不合格 |
| 3 | failed | 計算・検査プロセス・保存の失敗。完全な最終文書が残らない場合もある |
| 130 | cancelled | 捕捉した停止・時間上限。強制終了にはこの値を仮定しない |

inventory-v1 は投入領域・粒径・保存時刻別に、累積投入が浮遊＋壁面付着＋各出口＋入口再流出＋その他境界＋追跡不能と一致することを確認します。終端に至らない反発は数えません。保存時刻ちょうどの投入は次ステップの対象です。全粒子が正当な終端に早く着いたら以降の収支を保持します。終了時の浮遊は正常な残留です。

- 追跡数は整数で完全一致。単滴質量は ρπd³/6 [kg]。代表粒子質量を単滴質量で割ると 1 粒子の換算滴数です。全滴モードでは径別目標質量から滴数を四捨五入し、0 滴の行も保持します。代表重みは 1 に固定し、丸め差を別記します。全径が 0 の投入領域は拒否します。
- 換算滴数と質量は相対許容差 10⁻¹²、絶対許容差は 10⁻¹² 滴、質量は min(10⁻¹⁸ kg, 追跡粒子質量 × 10⁻⁶) です。浮動小数点の丸めを許す値で、物理精度の保証には使いません。分母 0 の割合は未定義です。
- 区間流量は左端を含み右端を除き、最終区間だけ右端を含みます。実際の幅で割り、積分と累積量を照合します。flow_rates は群と流路を掛け合わせて最大 100 万区間相当までです。
- 入口再流出、その他境界、始点評価への代替は警告です。旧版で入口区分がない場合はその他境界に含まれます。追跡中の計算停止・例外は実行失敗、完了後の収支違反は品質不合格です。
- 非反復積分の収束は適用外です。元 CFD の収束、単独計算の刻み依存性、実験との一致は未評価です。現在の契約では eligible_for_ranking は常に false とし、自動採用しません。外部ツールは操作・実終了値・文書と ID の一致、品質、用途別の制約と妥当性を個別に確認してください。
