# xflr5

xflr5 と同じ種類の解析を、GUI なしでコマンドラインから実行するためのツール群です。
Claude（Claude Code）がこのリポジトリを開くと、翼型や主翼・機体についての質問に対して
このツールで実際に計算し、数値とグラフで答えられるようになっています。

- **2D（翼型）**: xflr5 の XDirect と同じ XFoil エンジン
- **3D（主翼・機体）**: xflr5 の Miarex と同じ考え方の渦格子法（VLM）＋ XFoil 極曲線からの粘性抗力

## できること

| コマンド | 内容 |
|---|---|
| `polar` | 翼型の揚力・抗力・モーメントの極曲線（α または CL スイープ、複数レイノルズ数を並列計算） |
| `cp` | 指定迎角での圧力分布 Cp |
| `foil` | 最大翼厚・最大キャンバー、座標の書き出し（リパネル可） |
| `wing` | 直線テーパー翼の 3D 解析（翼幅・翼弦・後退角・上反角・ねじり下げを引数で指定） |
| `plane` | JSON で定義した機体（主翼＋水平尾翼＋垂直尾翼など）の 3D 解析 |
| `check` | 環境チェック |

3D 解析で得られるもの：CL・誘導抗力 CDi・粘性抗力 CDv・揚抗比・Cm・スパン効率 e、
中立点・静安定余裕・トリム迎角、横すべりの静安定微係数（CY_β・Cl_β・Cn_β）、
回転の微係数（Cl_p・Cn_p・Cl_r・Cn_r・Cm_q）、舵面（エルロン・昇降舵・ラダー）の舵効き、
尾翼容積（水平 Vh・垂直 Vv）、（質量を与えた場合）飛行速度・必要パワー・沈下率、
翼幅方向の揚力分布と局所失速の判定。

翼型は NACA 4/5 桁（`naca2412` など）か、Selig / Lednicer 形式の `.dat` ファイルで指定します。

## セットアップ（Ubuntu / Debian）

```bash
bash scripts/setup.sh
```

xfoil・Xvfb（仮想ディスプレイ）・X フォント・numpy・matplotlib をインストールして動作確認します。

## 使い方

翼型の極曲線（3 つのレイノルズ数）：

```bash
python3 -m xflkit polar naca2412 --re 2e5 5e5 1e6 --alpha -4 16 0.5 --plot out/polar.png
```

圧力分布：

```bash
python3 -m xflkit cp naca2412 --re 5e5 --alpha 6 --plot out/cp.png
```

テーパー翼（速度 12 m/s 固定）：

```bash
python3 -m xflkit wing --span 1.6 --root-chord 0.25 --tip-chord 0.15 --dihedral 4 --twist -2 --foil naca2412 --speed 12 --plot out/wing.png
```

機体（質量 0.9 kg で揚力＝重量となる速度で飛ぶ条件、重心 x = 0.085 m）：

```bash
python3 -m xflkit plane examples/glider.json --mass 0.9 --cg 0.085 --alpha -2 12 1 --plot out/glider.png --span-plot out/glider_span.png
```

主なオプション：
- 2D: `--mach`、`--ncrit`（既定 9）、`--xtr 上面 下面`（強制遷移位置）、`--panels`、`--flap ヒンジ位置 舵角`（単純フラップ）
- 3D: `--speed`（速度固定）または `--mass`（揚力固定）、`--cg X [Z]`、`--rho`、`--nu`、`--ny`、`--span-alpha`、`--inviscid`、`--deflect 舵面名=舵角`（機体ファイルの `controls` で定義した舵面）
- 共通: `--format table|json`（2D は csv も可）、`-o ファイル`

Claude に頼む場合は、たとえば次のように話しかけるだけで構いません。
- 「NACA 4412 を Re=3×10⁵ で解析して、最大揚抗比と失速角を教えて」
- 「翼幅 2 m、翼根 0.22 m、翼端 0.12 m の主翼で、質量 0.9 kg のときの最小沈下率は？」
- 「examples/glider.json の重心をどこに置けば静安定余裕 10% になる？」

## 機体ファイル（JSON）の書き方

`examples/glider.json` が完全な例です。xflr5 の翼定義表と同じ考え方です。

| 項目 | 意味 |
|---|---|
| `name` | 機体名 |
| `mass` | 質量 kg（任意。揚力固定解析に使用） |
| `cg` | 重心 `[x, z]` m（任意。モーメント基準点・静安定余裕・トリム） |
| `reference` | 基準 `{"area", "span", "chord"}`（任意。既定は最初の面＝主翼の平面形面積・翼幅・MAC） |
| `surfaces[].name` | 面の名前（最初の面が主翼） |
| `surfaces[].position` | 面の原点 `[x, y, z]` m |
| `surfaces[].tilt` | 取付角 deg（翼根前縁まわり、頭上げ正） |
| `surfaces[].mirror` | 左右対称に複製するか（既定 true。垂直尾翼は false） |
| `surfaces[].nx` | 翼弦方向パネル数（既定 8） |
| `sections[].y` | 翼根からのスパン位置 m（上反角に沿った展開長） |
| `sections[].chord` | 翼弦長 m |
| `sections[].offset` | 前縁の x 位置 m（後退） |
| `sections[].dihedral` | この断面より外側の区間の上反角 deg（垂直尾翼は 90） |
| `sections[].twist` | ねじり角 deg（1/4 翼弦まわり、頭上げ正。負がねじり下げ） |
| `sections[].foil` | 翼型：NACA 番号、`.dat` パス（JSON からの相対）、または `"flat"` |
| `sections[].ny` | この断面より外側の区間のスパン方向パネル数 |

座標系：x 後方、y 右翼方向、z 上方。単位は m・kg・度。

## 精度の検証

`tests/` に検証テストがあります（`python3 -m unittest discover -s tests -v`）。

| ケース | 本ツール | 参照値 |
|---|---|---|
| Warren-12 翼（VLM の標準検証ケース）CLα | 2.741 /rad | 2.743 /rad |
| 同 Cmα（翼頂点まわり） | −3.091 /rad | −3.10 /rad |
| 楕円翼のスパン効率 e | 0.996〜1.00 | 1 |
| NACA 2412 翼のゼロ揚力角 | −1.94° | −2.08°（薄翼理論） |
| 対称翼 NACA 0012 α=0 の CL・CM | 0 | 0 |

## 注意

- VLM は線形理論なので失速を再現しません。翼幅方向のどこかで局所 Cl が 2D の CL_max を超えると
  `stalled_strips` と `alpha_first_local_stall` で知らせます。それ以上の迎角の結果は参考程度です。
- 胴体・干渉・プロペラ・舵面の効果は含みません。
- 2D の失速後の結果や CL_max は XFoil の性質上、過大評価ぎみです。
- 3D 解析で使う XFoil 極曲線は `~/.cache/xflkit/polars` にキャッシュされ、2 回目以降は数秒で終わります。

XFoil © Mark Drela, Harold Youngren (GPL)。xflr5 © André Deperrois (GPL)。
