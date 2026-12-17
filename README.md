# xflr5

xflr5 と同じ翼型解析（XFoil エンジン）を、GUI なしでコマンドラインから実行するためのツール群です。
Claude（Claude Code）がこのリポジトリを開くと、翼型の質問に対してこのツールで実際に計算し、
数値とグラフで答えられるようになっています。

## できること

| コマンド | 内容 |
|---|---|
| `polar` | 揚力・抗力・モーメントの極曲線（α または CL スイープ、複数レイノルズ数を並列計算） |
| `cp` | 指定迎角での圧力分布 Cp |
| `foil` | 最大翼厚・最大キャンバー、座標の書き出し（リパネル可） |
| `check` | 環境チェック |

翼型は NACA 4/5 桁（`naca2412` など）か、Selig / Lednicer 形式の `.dat` ファイルで指定します。

## セットアップ（Ubuntu / Debian）

```bash
bash scripts/setup.sh
```

xfoil・Xvfb（仮想ディスプレイ）・X フォント・matplotlib をインストールして動作確認します。

## 使い方

```bash
python3 -m xflkit polar naca2412 --re 2e5 5e5 1e6 --alpha -4 16 0.5 --plot out/polar.png
```

```bash
python3 -m xflkit cp naca2412 --re 5e5 --alpha 6 --plot out/cp.png
```

```bash
python3 -m xflkit foil naca23012
```

主なオプション: `--mach`、`--ncrit`（既定 9）、`--xtr 上面 下面`（強制遷移位置）、`--panels`、
`--format table|csv|json`、`-o ファイル`。

Claude に頼む場合は、たとえば「NACA 4412 を Re=3×10⁵ で解析して、最大揚抗比と失速角を教えて」
のように話しかけるだけで構いません。

## テスト

```bash
python3 -m unittest discover -s tests -v
```

## 注意

- これは 2 次元翼型の解析です。3 次元の主翼・機体解析（xflr5 の Miarex: LLT / VLM / パネル法）は含みません。
- 失速後の結果や CL_max は XFoil の性質上、過大評価ぎみです。

XFoil © Mark Drela, Harold Youngren (GPL)。xflr5 © André Deperrois (GPL)。
