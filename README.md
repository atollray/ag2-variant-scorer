# ag2-variant-scorer

ヒト GRCh38 の変異を AlphaGenome 2 で採点し、組織・細胞ごとの発現とスプライシングの変化を集計する CLI です。SNV・indel・SV に対応します。

[採点と出力ファイル](docs/scoring.md) · [遺伝子別の集計と候補選び](docs/summary.md) · [検証例の再現](docs/validation.md)

## 準備する

Python 3.12 以上を使います。リポジトリのルートで仮想環境を作成し、有効にします。

**Windows（PowerShell）**

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**Linux（bash）**

```bash
python3 -m venv .venv
source .venv/bin/activate
```

**両 OS 共通**

```shell
python -m pip install --upgrade pip
python -m pip install .
ag2-variant-scorer --help
```

<details>
<summary>仮想環境を有効にせずに実行する</summary>

上のインストールと以降の例で、コマンド名を次のパスに置き換えます。

| OS | `python` | `ag2-variant-scorer` |
| --- | --- | --- |
| Windows | `.\.venv\Scripts\python.exe` | `.\.venv\Scripts\ag2-variant-scorer.exe` |
| Linux | `.venv/bin/python` | `.venv/bin/ag2-variant-scorer` |

Linux で `venv` や `ensurepip` が見つからない場合は、使用する Python に対応する仮想環境用パッケージを用意してください。

</details>

## 公開例を1件採点する

[APOL4 の SNV](examples/apol4.tsv) について、S状結腸（`UBERON:0001159`）の `RNA_SEQ` スコアを取得します。[公式チュートリアル](https://www.alphagenomedocs.com/colabs/v2/splicing_variant.html)

### 1. 参照配列と照合する

非圧縮の GRCh38 FASTA と、同じ場所にある `<FASTA名>.fai` が必要です。索引は `samtools faidx /path/to/GRCh38.fa` で作れます。この例では染色体名が `chr22` の FASTA を使います。

以下のパスを手元のものに置き換えます。`--dry-run` はローカルで実行でき、API キーは不要です。

```shell
ag2-variant-scorer score --input examples/apol4.tsv --reference "/path/to/GRCh38.fa" --condition UBERON:0001159 --scorer RNA_SEQ --dry-run
```

`REF-verified rows: 1`、`Rejected rows: 0`、`Planned score calls: 1` を確認してから進みます。

### 2. API からスコアを取得する

[API キー](https://alphagenome.google/api) をリポジトリ外のファイルに保存します。環境変数 `ALPHAGENOME_API_KEY` を設定した場合は `--api-key-file` を省略できます。

**送信する情報**は変異の座標・REF・ALT、予測窓、条件、スコアの種類です。`input_id` と入力の追加列はローカルに残ります。実データ、キー、出力、キャッシュはリポジトリ外で管理してください。

```shell
ag2-variant-scorer score --input examples/apol4.tsv --reference "/path/to/GRCh38.fa" --condition UBERON:0001159 --scorer RNA_SEQ --output-dir runs/apol4 --api-key-file "/path/to/private/api_key.txt"
```

`--output-dir` には新しいフォルダを指定します。この採点結果のフォルダを **run** と呼びます。

| `runs/apol4/` で見るファイル | 確認すること |
| --- | --- |
| `requests.tsv` | 条件ごとの取得状態とスコア行数 |
| `scores.tsv` | 遺伝子・トラックごとの `raw_score` と補完区分 `imputation_mode` |
| `rejected.tsv` | 除外された行と理由。除外がある場合のみ作成 |

## 結果を集計する

同じ run から何度でもオフラインで集計できます。集計先の新しいフォルダを **summary** と呼びます。

**遺伝子と変異の概要を見る**には、通常の集計を実行します。`gene_summary.tsv` に遺伝子別の順位、`variant_summary.tsv` に変異別の評価範囲が出ます。

```shell
ag2-variant-scorer summarize --run-dir runs/apol4 --output-dir runs/apol4-summary
```

**[ag2-variant-viewer](https://github.com/atollray/ag2-variant-viewer) で見る**には、`--gene-conditions` で遺伝子・条件別に集計します。通常の集計は省略できます。

```shell
ag2-variant-scorer summarize --run-dir runs/apol4 --output-dir runs/apol4-genes --gene-conditions
```

Viewer の **Get prediction** で run に `runs/apol4`、summary に `runs/apol4-genes` を指定します。閾値を設けていないので **run の全変異・条件** を選びます。詳細予測の新規取得には Viewer 側の認証（環境変数は `ALPHA_GENOME_API_KEY`）が必要です。

この例で確認できるのは RNA の順位です。Splicing 統合図には [スプライシング3種を含む採点例](docs/scoring.md) を使ってください。

<details>
<summary>閾値を指定して候補を選ぶ</summary>

通常集計では `--threshold RNA_SEQ=0.5` のようにスコアごとの下限を指定します。数値は記法の例です。

Viewer 用に候補を絞る場合は、[選別条件の TOML](docs/summary.md) を用意します。`--review-policy` は `--gene-conditions` を含みます。

```shell
ag2-variant-scorer summarize --run-dir runs/apol4 --output-dir runs/apol4-review --review-policy review.toml
```

`review_pairs.tsv` で候補の変異と遺伝子の組を確認できます。`gene_conditions.tsv` には選別前の全件が残ります。

</details>

## 自分の変異を採点する

次の5列を UTF-8 のタブ区切りで保存し、公開例の `--input` を置き換えます。

```tsv
input_id	chromosome	position	ref	alt
apol4	chr22	36201698	A	C
```

- `input_id` は入力内で一意にし、染色体名は FASTA に合わせます。座標は GRCh38 の 1-based です。
- `ref` と `alt` には A/C/G/T の実配列を入れます。indel・SV は VCF 形式のアンカー塩基を含め、`<DEL>` や `<DUP>` は実配列に変換します。
- `--condition` と `--scorer` は繰り返し指定できます。予定件数は **REF 照合を通った入力行数 × 条件数** です。1条件の複数スコアは1件にまとめます。

<details>
<summary>条件ごとに異なるスコアを指定する</summary>

条件とスコアを TOML にまとめ、`--condition` と `--scorer` の代わりに `--panel` を使います。[網膜・RPE のパネル例](panels/retina-rpe.toml) は4条件で `SC_GENE_EXPRESSION` を取得します。

```shell
ag2-variant-scorer score --input examples/apol4.tsv --reference "/path/to/GRCh38.fa" --panel panels/retina-rpe.toml --dry-run
```

</details>

スプライシングの統合値は、必要な3成分が揃わないと空欄です。**欠測とゼロを区別**し、実測データに対応する `observed` と補完予測を分けて確認してください。[変異単位の集計](docs/scoring.md) · [遺伝子単位の集計](docs/summary.md)

## 中断した処理を再開する

同じ run を指定すると、`run.sqlite` に記録された進捗から失敗分と未実行分を再開します。元の入力と条件は run から読み込みます。

```shell
ag2-variant-scorer resume --run-dir runs/apol4 --api-key-file "/path/to/private/api_key.txt"
```

別の run でも結果を再利用する場合は、初回の `score` から共通の `--cache-dir` を指定します。

<details>
<summary>キャッシュを使った場合の新規取得件数を見積もる</summary>

```shell
ag2-variant-scorer score --input examples/apol4.tsv --reference "/path/to/GRCh38.fa" --condition UBERON:0001159 --scorer RNA_SEQ --dry-run --cache-dir cache/ag2
```

`Cached scorer results` は再利用できるスコア数、`Uncached score calls (upper bound)` は新規取得件数の上限です。[再利用の条件とエラー対応](docs/scoring.md)

</details>

## データの保管とライセンス

`variants.tsv` には追加列を含む入力、実行 DB には変異と結果、共有キャッシュには取得済みの応答が残ります。公開例の `runs/` と `cache/` は Git の除外対象です。

`ag2_variant_scorer/reference.py` は AG1 版 CLI（`9b768c1`）の次の処理を再利用しています。[FASTA の読み取り](https://github.com/atollray/alphagenome-variant-scorer/blob/9b768c199dfcfc4c7e2b3acbb003c8c7c54545dc/src/alphagenome_variant_scorer/reference.py)・[REF 照合](https://github.com/atollray/alphagenome-variant-scorer/blob/9b768c199dfcfc4c7e2b3acbb003c8c7c54545dc/src/alphagenome_variant_scorer/variants.py)

CLI は [Apache-2.0](LICENSE) です。API と予測結果の利用範囲・再配布・臨床判断に関する条件は [AlphaGenome 利用規約](https://alphagenome.google/terms) と [公式 FAQ](https://www.alphagenomedocs.com/faqs.html#what-terms-of-use-apply-and-is-commercial-access-available) を確認してください。

AlphaGenome Atlas の事前計算済み SNV の照会には [AG1 版 CLI](https://github.com/atollray/alphagenome-variant-scorer) を使います。
