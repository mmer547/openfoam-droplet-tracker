# OpenFOAM 液滴追跡の開発ルール

## 変更と検証

- 編集前に対象ファイルを読み、既存の実装や記述に合わせる。変更は依頼の範囲に絞り、不要な大規模リファクタリングを避ける。
- 既存の変更や計算結果を破棄しない。検証で作成した一時ファイルは作業後に削除する。
- 保存済みの `.drops` を分析するときは、OpenFOAM の流れ場を再読み込みしない。
- 計算処理を変更した場合は、物理モデルの前提、単位、境界条件、粒径別の個数・質量収支を確認する。
- 機能改修ごとに、コミット前にリポジトリのルートで自動テストを実行する。失敗した場合は原因を調べ、修正後に再実行する。未検証の項目は明示する。

Windows では ParaView 6.1.1 付属の `pvpython` を使う。PowerShell での実行例を示す。

```powershell
& 'C:\Program Files\ParaView 6.1.1\bin\pvpython.exe' -m unittest discover -s tests
```

NumPy と VTK を導入した Python 環境では、`python -m unittest discover -s tests` でも実行できる。

## Git と GitHub

原則として、改修内容ごとにローカルでコミットを分け、GitHub へのプッシュと同期確認まで行う。以下は `main` で作業する場合の手順とする。

1. 通常権限で `git status --short --branch` と `git diff` を確認し、作業前からある変更を区別する。
2. 対象ファイルを指定して `git add` し、`git diff --cached` と `git diff --cached --check` でコミット内容を確認する。計算結果（`droplet-results/`、`*.drops` など）、個人設定（`defaults.json`、`theme.json` など）、`.codex/config.toml`、認証情報、検証用の一時ファイルは含めない。
3. 通常権限で `git commit` を実行する。検証目的の空コミットは作成しない。
4. `git remote get-url --push origin` で送信先が `mmer547/openfoam-droplet-tracker` であることを確認し、`git log --oneline origin/main..main` で送信対象を確認する。
5. このプロジェクトの Windows 版 Codex 環境では、通常権限での認証時に Git 付属のシェルが起動できなかったため、`git push origin main` だけ権限昇格を申請する。履歴の書き換えや強制プッシュは行わない。
6. プッシュ後は通常権限で次のコマンドを実行する。ローカルの `HEAD`、`main`、`origin/main` と、GitHub から直接取得した `refs/heads/main` のコミット ID が一致することを確認し、作業ツリーの状態を報告する。

```sh
git rev-parse HEAD refs/heads/main refs/remotes/origin/main
git ls-remote origin refs/heads/main
git status --short --branch
```

プッシュが拒否された場合やコミット ID が一致しない場合は、同期済みと扱わず、原因を調べて報告する。認証情報をコピーしたり平文で保存したりしない。権限やネットワークの設定変更が必要な場合は、このプロジェクトに限定した変更案を提示して確認を取る。
