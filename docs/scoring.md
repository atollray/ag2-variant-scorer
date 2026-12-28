# 採点の設定と出力ファイル

[README に戻る](../README.md) · [遺伝子別の集計](summary.md)

## スプライシングと RNA を一緒に採点する

[APOL4 の入力](../examples/apol4.tsv) に対し、S状結腸で RNA とスプライシング3種を指定します。README と同じ仮想環境で、参照配列とキーファイルのパスを置き換えて実行します。出力先は新規フォルダです。

```shell
ag2-variant-scorer score --input examples/apol4.tsv --reference "/path/to/GRCh38.fa" --condition UBERON:0001159 --scorer RNA_SEQ --scorer SPLICE_SITES --scorer SPLICE_SITE_USAGE --scorer SPLICE_JUNCTIONS --output-dir runs/apol4-splice --api-key-file "/path/to/private/api_key.txt"
ag2-variant-scorer summarize --run-dir runs/apol4-splice --output-dir runs/apol4-splice-genes --gene-conditions
```

Viewer でこの組の run と summary、GENCODE v46 注釈を指定し、詳細予測を取得します。統合図には対応する遺伝子別スコアとトラックが必要です。[公式の複数スコアの取得例](https://www.alphagenomedocs.com/colabs/v2/splicing_variant.html#score-the-variant)

## 入力と複数条件

- 検証済みの変異は SNV、短い挿入・欠失、単純な SV 欠失、同方向のタンデム重複（1コピー追加）です。AnnotSV の端点からは構造に応じた実配列を用意します。REF の上限は 1,048,576 bp で、全塩基を FASTA と照合します。
- `--condition` に [参照条件の CURIE](https://www.alphagenomedocs.com/colabs/v2/choosing_a_condition.html) を指定します。以下の PowerShell 例は黄斑の錐体と網膜色素上皮（RPE）に同じ5種類のスコアを適用します。

```powershell
ag2-variant-scorer score --input examples/apol4.tsv --reference 'C:\path\to\hg38.fa' `
  --condition 'UBERON:0000053_CL:0000573' --condition 'UBERON:0000053_CL:0002586' `
  --scorer SC_GENE_EXPRESSION --scorer RNA_SEQ `
  --scorer SPLICE_SITES --scorer SPLICE_SITE_USAGE --scorer SPLICE_JUNCTIONS `
  --output-dir 'C:\path\to\data\ag2-retina-rpe' --api-key-file 'C:\path\to\private\api_key.txt'
```

この2条件のスプライシングは探索的な補完予測（`imputed_exploratory`）です。トラックごとの `imputation_mode` を確認してください。[公式の補完予測ガイド](https://www.alphagenomedocs.com/user_guides/imputation.html)

1変異・1,048,576 bp 窓・1条件を1件と数えます。例えば REF 照合を通った1,000行に [4条件のパネル](../panels/retina-rpe.toml) を適用すると予定は4,000件です。使用したパネルと条件ごとのスコアは `request.json` に残ります。[AG2 の条件指定](https://www.alphagenomedocs.com/user_guides/ag1_vs_ag2.html#conditions)

## run の中身

| 出力 | 内容 |
| --- | --- |
| `scores.tsv` | 遺伝子・接合部・トラック別のスコア。`input_id`、`requested_condition`、`requested_scorer`、`raw_score`、`imputation_mode` を保持 |
| `conditions.tsv` | 指定した参照条件のメタデータ |
| `requests.tsv` | 要求ごとの状態とスコア行数 |
| `splicing_summary.tsv` | スプライシング3種をすべて指定した場合に、変異・条件ごとの成分値と統合値を保存 |
| `variants.tsv` | 入力変異の控え |
| `request.json` | 指定条件・スコア、モデルとSDK版などの実行記録 |
| `run.sqlite` | 中断後の再開に使う進捗と取得済み応答 |
| `rejected.tsv` | REF不一致などで除外した入力行と理由。該当時のみ作成 |

### 変異単位のスプライシング

変異・条件ごとに、成分別に有限な `observed` トラックの最大絶対値を取ります。[統合式](https://www.alphagenomedocs.com/colabs/v2/splicing_variant.html#combine-the-splicing-scores) は `SPLICE_SITES + SPLICE_SITE_USAGE + SPLICE_JUNCTIONS / 5` です。

- 各成分は異なる遺伝子や接合部に由来する場合があります。遺伝子を揃えるには [遺伝子別の集計](summary.md) を使います。
- 欠けた成分を `missing_observed_components` に記録し、統合値は空欄にします。上の錐体・RPE の例では補完予測の個別値が `scores.tsv` に残ります。

## エラーと再開

| 状況 | 処理と対応 |
| --- | --- |
| 不正な入力行 | その行を除外し、処理可能な行を続行します。終了コードは 1 です。`rejected.tsv` を確認します。 |
| 取得中の API エラー | 取得済みの結果を保存して停止します。終了コードは 1 です。原因を解消し、`resume` で再開します。 |
| 取得中の Ctrl+C | 取得済みの結果を出力し、終了コード 130 を返します。強制終了時は最後の SQLite 保存分まで復元できます。 |

`resume` は同じモデル指定・SDK・スコア設定を使い、キャッシュの指定も引き継ぎます。取得済みの応答だけで完了する場合は認証を省略できます。実行 DB とキャッシュはローカルのファイルシステムに置きます。Linux の排他と再開は WSL2 の ext4 で確認しています。

## 共有キャッシュの範囲

- 同じ変異・窓・条件・モデル指定・SDK 版で設定が一致するスコアを再利用し、未取得分を条件ごとにまとめて取得します。0行の応答はその run 内で完了扱いとし、共有キャッシュには行のある応答を保存します。
- `--dry-run --cache-dir` は既存キャッシュを読み取るだけです。重複入力は同じ run 内でも再利用できるため、実際の取得件数は見積もりの上限を下回る場合があります。再開時は実行 DB から共有キャッシュの不足分を補います。
- `requests.tsv` の `api` / `cache` と `retrieved_at_utc` で出所と元の取得時刻を確認できます。`request.json` の `attempted_score_calls` は CLI が開始した `score_variant()` の累計です。[SDK 内部の再試行](https://github.com/google-deepmind/alphagenome/blob/v2.0.0/src/alphagenome/protos/v2/grpc_service_config.json) は含みません。
- [API 応答](https://github.com/google-deepmind/alphagenome/blob/v2.0.0/src/alphagenome/protos/v2/dna_model_service.proto#L193-L222) からサービス側のモデル改訂 ID は得られません。更新後の値を取得するには新しい run とキャッシュを使います。

## スクリプトを直接実行する

リポジトリのルートで `python -m pip install -r requirements.txt` を実行すると、従来の `python score.py`、`python score.py --resume DIR`、`python summarize.py` も使えます。
