# OpenFOAM 液滴追跡

OpenFOAM で計算した気体の流れ場を使い、入口境界面や装置内部の指定位置から液滴を投入します。投入領域・粒径ごとに、各出口を通過した液滴、領域内に残った液滴、壁面に付着した液滴の個数と質量を確認できます。

追跡時に OpenFOAM の計算結果を読み込みます。保存済みの `.drops` を分析するときは、元のケースや OpenFOAM の実行環境は不要です。

## 起動方法

追跡計算と自動テストには Python 3.9 以上と NumPy、VTK が必要です。動作確認済みの Python 3.12 を推奨します。保存結果の閲覧には Python の標準ライブラリを使います。

リポジトリのルートで次のコマンドを実行します。

```sh
python -m pip install numpy vtk
python droplet_app.py
```

Windows では [start_droplet.cmd](start_droplet.cmd) からも起動できます。有効な仮想環境、リポジトリ直下の `.venv`、ParaView の `pvpython.exe`、`python` の順で探します。Python 環境を指定したい場合は、その環境で `python droplet_app.py` を実行してください。

ブラウザーが開かないときは、端末に表示された `http://127.0.0.1` から始まる URL を同じ PC で開きます。終了するときは端末で Ctrl+C を押します。

## 液滴を追跡する

1. 静止メッシュの再構築済みケースを用意します。ケース直下に空のファイル `case.foam` を作成し、`constant/polyMesh` と保存時刻の速度場 `U` があることを確認します。`case` の部分は任意ですが、ファイル名が `.foam` だけだとアプリで読み込めません。
2. 「投入条件」の「参照」で作成したファイルを選びます。気体の入口と、流出量を集計する出口を確認します。出口は複数指定できます。
3. 入口から投入する場合は「入口境界面」のままにします。装置内部から投入する場合は「形状・位置を指定」で[断面や3D形状を見ながら位置を指定](docs/gui.md#装置内部から液滴を投入する)します。「＋ 領域を追加」で複数の領域を設定できます。
4. 液体密度、粒径、投入量、壁面条件、計算時間を設定し、「追跡計算を開始」を押します。質量から実際の滴数を求めて全滴追跡する場合は、開始前に画面の追跡数を確認してください。
5. 「粒径別収支」で出口別の個数や質量を、「空間分布」で浮遊・付着位置や軌跡を確認します。どちらの画面でも保存時刻を順に再生できます。

結果は既定で `droplet-results/` に保存されます。再表示するときは画面上部の「保存結果」から選択します。別のフォルダーを使う場合は `python droplet_app.py --results フォルダー名` で起動してください。**結果ファイルには元のケースのパスが含まれます。** 外部に共有するときは記録内容を確認してください。

## GUI の条件を CLI や Python で再利用する

「投入条件」の「解析条件の保存・読込と再実行コマンド」で、全領域と粒径、確定シードを JSON に保存できます。「検証用に保存」は入力を調べる要求、「条件を保存」は計算用の要求を作ります。保存ごとに新しい実行先を割り当てます。

```sh
python -m droplet_tracker capabilities
python examples/prepare_box.py droplet-results/demo
python -m droplet_tracker validate droplet-results/demo/validate.json --json
python -m droplet_tracker run droplet-results/demo/box.json --json
python -m droplet_tracker check droplet-results/demo/check.json --json
python droplet_app.py --results droplet-results/demo/runs
```

初回用の例です。再度試す場合は新しいフォルダー名を使ってください。GUI で「保存結果」から `r01/result.drops` を開きます。出口別の通過量、壁面付着、残留と追跡不能を確認できます。収支検査の合格だけで実験との一致や設計への採用は判定しません。

- [AI-Ready Level 2 の入出力、派生実行、検査と再現](docs/ai-ready.md)
- [往復試験、互換性と計算負荷の測定](docs/ai-ready-verification.md)

## 使い方と構成

| 目的 | 参照先 |
|---|---|
| 液滴に働く力、粒径と沈降速度の関係、時間積分、壁面接触を理解する | [液滴の物理モデルと数値解法](docs/physics.md) |
| 90°曲がり管での液滴付着率を実験と比較する | [Wilson の曲がり管での検証結果](docs/wilson-bend-validation.md) |
| 時間刻みと液滴半径が付着率に与える影響を確認する | [時間刻みと壁面接触判定の検証](docs/wilson-time-step-contact.md) |
| 時間積分と交差判定の改良が曲がり管の予測に与える影響を比べる | [Wilson の曲がり管での 4 方式の比較](docs/wilson-method-comparison.md) |
| 抗力、反発、気流補間の精度と OpenFOAM との軌道差を確認する | [単一液滴と渦流れによる検証、OpenFOAM との軌道比較](docs/particle-verification.md) |
| 時間積分の方法を選ぶ | [始点評価と中点評価の位置誤差と計算時間](docs/time-integration-verification.md) |
| ステップ途中での壁面接触の見逃しを確認する | [曲線判定と線分判定の接触時刻と計算時間](docs/wall-contact-verification.md) |
| 曲線判定の高速化が計算時間や接触位置に与える影響を確認する | [壁面接触の探索を省略できる条件と検証結果](docs/wall-contact-performance.md) |
| 投入条件、ガス物性、壁面処理、収支の読み方を確認する | [画面の使い方](docs/gui.md) |
| コマンドラインで追跡し、CSV や VTK ファイルを出力する | [コマンドラインの使い方](docs/cli.md) |
| cellPoint 補間とセル面追跡に必要なデータを出力する | [OpenFOAM の事前処理](docs/cli.md#openfoam-の事前処理) |
| アプリを起動する | [GUI](droplet_app.py)・[コマンドライン](track_particles.py) |
| 気体物性、壁面処理、並列計算、結果の保存と読み込みの実装を確認する | [droplet_tracker/](droplet_tracker/) |
| 画面の実装を確認する | [web/](web/) |
| 自動テストを確認する | [tests/](tests/) |

対象は、液滴から気体への運動量の影響を無視できる希薄な流れです。液滴は直径・密度が一定の球とし、蒸発、分裂、液滴同士の衝突、液膜は扱いません。

## 自動テスト

リポジトリのルートで実行します。ユーザーの OpenFOAM ケースや保存結果は使いません。

```sh
python -m unittest discover -s tests
```

今回の自動テストは Windows の ParaView 6.2.1 付属の Python 3.12.10、NumPy 1.26.4、VTK 9.7.2 で実行しました。
