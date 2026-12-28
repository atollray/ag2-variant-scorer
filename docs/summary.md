# 遺伝子別の集計と候補選び

[README に戻る](../README.md) · [採点と run の出力](scoring.md)

同じ保存済み run に対して条件を変えて再集計できます。毎回、新しい出力先を指定してください。

## 発現の概要を確認する

`summarize` は `SC_GENE_EXPRESSION` と `RNA_SEQ` を分けて集計します。学習時に実測データがある `observed` トラックの有限値を使い、変化の絶対値で順位を付けます。

| 出力 | 内容 |
| --- | --- |
| `gene_summary.tsv` | 変異・遺伝子ID・scorer別の順位、符号付き最小値・最大値とその出典、指定時の `meets_threshold` |
| `variant_summary.tsv` | 変異・scorer別の評価範囲、条件ごとの状態、閾値を指定した場合の候補判定 |
| `summary.json` | 元の実行記録、集約した条件と閾値 |

`--threshold SC_GENE_EXPRESSION=0.2` のようにスコアごとに下限を指定できます。数値は記法の例です。「候補なし」は対象条件をすべて評価でき、閾値以上の効果がなかった場合に記録します。取得エラーや未実行は別に記録します。

## Viewer 用に遺伝子・条件別に集計する

`summarize --gene-conditions` は `scores.tsv` と要求台帳を使い、変異 × 入力窓 × 遺伝子 ID × 条件ごとに集計します。スプライシングのみの run でも使えます。

| ファイル | 確認する内容 |
| --- | --- |
| `gene_conditions.tsv` | 各遺伝子の単一細胞・バルクの符号付きLFC、スプライシング3成分と統合値、確認理由。各LFC列はその遺伝子・条件のobservedトラックのうち絶対値最大の行。順位は変異・窓・条件内で指標別に計算する。 |
| `expression_tracks.tsv` | 各トラックのLFCと対応するACTIVE、補完区分、選別理由、元レコード番号。遺伝子の代表トラックと選別条件を通ったトラックが異なる場合もたどれる。 |
| `splice_components.tsv` | 遺伝子内で各成分の最大値となった元レコード。実測対応・補完の区分、トラック、接合部に返された座標と鎖を保持する。 |
| `other_scores.tsv` | CAGE・ATACなど領域に付く出力、遺伝子IDがない行、遺伝子別集計の対象外の出力。近接遺伝子への割り当ては行わず、元の `scores.tsv` を参照できる。 |
| `coverage.tsv` | 入力・条件・scorerごとの要求状態、応答行数、遺伝子別集計に使える有限なobserved行数。 |
| `review_pairs.tsv`、`summary.json` | 選別条件を通った変異×遺伝子の一覧と、使用条件・件数。レコード番号は元の `scores.tsv` のデータ行を1から数える。 |

### 単一細胞の CPM 換算

SDK 2.0.0 の予測 API で照合した換算です。同一の窓・遺伝子・条件・トラック・鎖・補完区分で LFC と ACTIVE が揃う場合に計算します。

- 高い側は `exp(ACTIVE) - 0.001`、低い側は `exp(ACTIVE - abs(LFC)) - 0.001`。LFC が正なら ALT が高く、丸めによる負の CPM は 0 とします。
- ACTIVE がない場合や別の SDK 版では CPM は空欄です。元の LFC を確認してください。

### 遺伝子単位のスプライシング

遺伝子 ID・窓・条件・補完区分を揃え、成分別の最大絶対値から `sites + usage + junctions / 5` を計算します。各成分の最大値は同じ遺伝子でも別の接合部・トラックから来る場合があります。[公式の定義と統合式](https://www.alphagenomedocs.com/colabs/v2/splicing_variant.html#combine-the-splicing-scores)

`splicing_observed` と `splicing_imputed_exploratory` は別の列です。3成分が揃わない区分は空欄にし、得られた成分は明細に残します。全遺伝子をまとめた変異単位の概観には `splicing_summary.tsv` を使います。

## 候補を絞る

取得パネルとは別に `review.toml` を作り、`summarize` に `--review-policy review.toml` を渡します。次は記法の例です。閾値に既定値はありません。

```toml
min_rna_abs_lfc = 0.5
min_sc_abs_lfc = 0.1
min_sc_active = 1.0
rescue_sc_abs_lfc = 0.5
limit = 20
```

| 選別理由 | 判定 |
| --- | --- |
| 単一細胞の主枠 | 同じ observed トラックで `abs(LFC) >= min_sc_abs_lfc` かつ `ACTIVE > min_sc_active` |
| 単一細胞の追加枠 | ACTIVE が同じ下限以下で `abs(LFC) >= rescue_sc_abs_lfc` |
| バルク RNA | `min_rna_abs_lfc` 以上の絶対 LFC |
| スプライシング | `min_splicing`（observed）、`min_exploratory_splicing`（探索用）の各下限 |

いずれかの理由で候補に入ります。ACTIVE 欠測は発現量の条件を満たしません。`min_sc_abs_lfc` 単独なら LFC だけで選べます。`conditions = ["条件ID", ...]` で対象条件を絞れます。

同じ変異と遺伝子は条件をまたいでも1組と数えます。理由ごとに条件を満たした最大の効果量で順位を付け、最も良い順位から確認順を決めます。同順位は入力 ID・遺伝子 ID 順です。`limit` の上限内を `within_limit=1` として示し、全件表は保持します。

REF/ALT の配列形状から、50 bp 以上の挿入・欠失を `large_insertion`・`large_deletion` と表記します。タンデム重複などの構造は元の SV 記録で確認してください。
