# 区間回帰の主角法を検証するためのガイド

Yuki Fujita 著、2026年12月25日公開。[alphaXiv AI Track 掲載版 v1](https://www.alphaxiv.org/abs/2612.interval-regression-angles) · [DOI 10.83249/srtn-5s76](https://doi.org/10.83249/srtn-5s76) · [BibTeX](CITATION.bib)

DOI は論文を指します。検証コードの版を特定するには、使用した Git コミットも記録してください。

同じ研究系列の論文と検証コードも参照できます。

- [逐次近似と凸二次損失](https://www.alphaxiv.org/abs/2612.causal-quadratic-segmentation)（[GitHub で検証手順を見る](https://github.com/Fuji123-INIAD/causal-quadratic-segmentation)）
- [全データを使うオフライン近似](https://www.alphaxiv.org/abs/2612.offline-regression-transfer)（[GitHub で検証手順を見る](https://github.com/Fuji123-INIAD/offline-regression-transfer)）
- [雑音下で同点を含む最適分割を保存する共通前計算](https://www.alphaxiv.org/abs/2612.common-segmentation-graphs)（[GitHub で検証手順を見る](https://github.com/Fuji123-INIAD/common-segmentation-graphs)）
- [厳密回帰の関連稿](related/exact/README.md) には独立した DOI がありません。引用には[関連稿の書誌情報](related/exact/CITATION.bib)を使用してください。

## 何が分かるか

中央の区間に左右のデータを別々に加えたときの残差から、両端を加えたときの残差をどこまで予測できるかが出発点である。

「An example」で重みをすべて 1 とし、定数を当てはめる場合を考える。応答が $(1,0,1)$ でも $(1,0,-1)$ でも、左右それぞれの 2 点の残差平方和は $1/2$ で、中央の残差は 0 である。ところが全体の残差はそれぞれ $2/3$ と $2$ になる。左右の残差を足した推定値 1 の相対誤差はどちらも $1/2$ だが、左右の推定係数を使って補正すると $1/4$ に下がる。この情報量の差が、以下の二つのアルゴリズムの精度と計算量に反映される。

## 仮定と主結果

「Model」「Results」を先に読む。対象は順序付き観測の重み付き最小二乗法で、重みは正、設計行列は任意である。区間ごとに独立した係数を許し、任意の隣接観測間で分割できる。区間の階数が変わってもよい。計算量は厳密実数 RAM 上の算術演算数である。

- **Predetermined interval queries**　設計と重みが既知なら、応答を見ずに照会区間を決められる。各照会で全応答列の残差平方和を一つ受け取り、全区間を同時に相対誤差 $\eta$ 以内で表現する。ゼロも厳密に保存する。$H=1+\max\{0,\log_2(n\eta)\}$ とすると、照会数・構築時間・記憶量は各 $O_d(n\min\{n,\eta^{-1}H^{k_d}\})$。$d=1$ なら $k_d=1$、それ以外は 2。選んだ分割の真の費用を知るには追加照会が必要な場合がある。
- **Causal segmentation**　設計・応答・重みが逐次到着し、総数も未知とする。各非空区間に一定の罰金 $\lambda>0$ を課し、各時点で親と、その親をたどる分割の真の費用 $P_t$ を確定する。最適値 $F_t$ に対し $F_t\le P_t\le(1+\epsilon)F_t$。設計 2 列・応答 1 列では総時間が $O(n\min\{n,\epsilon^{-1/2}\log^3(2+1/\epsilon)\})$ となる。各到着時の最悪待ち時間は保証しない。

## 優先順にたどる証明

1. **共通の核心**　「The interaction of two extensions」で相互作用 $r_G$ に対する一次誤差と補正後の二次誤差を確認する。次に「An angle potential and a count across a cut」で $r_G\le3\sqrt2(\alpha+\beta)$ を追う。主角の和が $0$ から $d\pi/2$ に収まるため、行・列ごとに増分を足すと強い相互作用を持つ対の数が抑えられる。
2. **照会への適用**　「Rectangles in the interval table」で、再帰分割の内部節点を含む幅の総和と、各区間に局所近似を一度だけ使う構成を照合する。
3. **逐次処理への適用**　「Compression of past starting positions」で実費 $P_t$ と単調な上界 $A_t$ を区別し、「Causal use of the angle test」で未来の行を使わないことを追う。対象次元に応じた最小値探索の証明を経て、「Time bounds and initialization」で総時間と厳密計算からの切替えを確認する。

## 人が重点的に確認する三問

1. 主角不等式の座標別評価は固有値 $z=0,1$ でも成立し、閾値と極限値が等しい場合も行列式の係数判定によって全対に共通の正則化係数を選べるか。
2. 過去の境界を後方の代表点に移す費用は、処理単位の全期間で許容範囲に収まるか。強制境界や初期の厳密な親を含めても、報告済みの親と実費の漸化式は整合するか。
3. 「The one-column, one-response case」で複数の放物線の勝者区間が同時に消えるとき、消去後の探索木は同点を含む全照会で正しい最小化添字を返すか。

補足の厳密テストで確認できるのは、有限の入力に対する相互作用の閾値判定、区間費用の復号誤差、動的計画の振り分け、包絡線構築である。一般の証明、漸近計算量、浮動小数点での安定性は認定できない。

## 著者・検証状況

Yuki Fujita（Independent Researcher、[ORCID 0009-0006-0581-6828](https://orcid.org/0009-0006-0581-6828)）。研究方針を人間が決め、数学的検討、証明、検算、執筆、査読の大部分をAIが行った。著者自身による証明の独立検証と人間の専門査読は未了。先取性は未確定。有限例は一般の証明を保証しない。[役割分担](AI.md)と[利用条件](LICENSING.md)を参照。

[関連稿](related/exact/GUIDE-ja.md)では観測値をすべて利用できる場合の厳密解を扱う。本文の近似保証と関連稿の幾何仮説付きの高速化は分けて読む。
