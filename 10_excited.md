# 励起状態計算

ここでは単一スレーター行列式を用いた計算手法により励起状態計算をする手法を取り扱います。
具体的には、(linear-response) time-dependent density functional theory (TD-DFT)と、
equation-of-motion coupled-cluster (EOM-CC)を使ってみます。
どちらの手法も、特に面倒な入力ファイルの作成が必要ありません。

ここで扱う励起状態は、回転や振動の励起状態ではなく、電子の遷移に伴う励起状態です。
すでに授業でも勉強したと思いますが、例えばHOMOの電子がLUMOへと電子が遷移するような過程です。
多くの場合は数eV単位となり、可視光領域の光を吸収します。
これらの計算で吸収スペクトルのシミュレーションや、蛍光・燐光のシミュレーションなどを行う事ができます。

## TD-DFT計算

[TD-DFT計算](https://sunqm.github.io/pyscf/tddft.html)は、configuration interaction singles (CIS)計算と類似の点が多いです。
とは言え、最近はTD-DFTはCISの計算コストとほとんど同じで、なおかつTD-DFTの方が精度が良いため、
CISが用いられることは少ないです（個人の感想です）。
なので、とりあえずはTD-DFTが扱えれば励起状態計算のとっかかりとなるでしょう。
具体的には、TD-DFTからHartree--Fockの理論を用いて、さらにTamm--Dancoff近似を用いると、CISになります。

とりあえず、以下の通り、ethyleneの励起状態計算をしてみます。
最初に基底状態（S<sub>0</sub>と言います）で構造最適化して、励起状態計算を行うというのが良くある流れです。
これで、分子が吸収する光の波長を計算することができます。
以下の構造は、既にS<sub>0</sub>で構造最適化を行ってあります。

```python
  1 from pyscf import gto, dft, tddft
  2 
  3 mol = gto.M(verbose=4,
  4             atom= [["C",(0.00000000, 0.00000000,-1.25818248)],
  5                    ["C",(0.00000000, 0.00000000, 1.25818248)],
  6                    ["H",(0.00000000, 1.74600192,-2.34319393)],
  7                    ["H",(0.00000000,-1.74600192,-2.34319393)],
  8                    ["H",(0.00000000, 1.74600192, 2.34319393)],
  9                    ["H",(0.00000000,-1.74600192, 2.34319393)]],
 10             basis="6-31G(d)",unit="Bohr")
 11 mf = dft.RKS(mol)
 12 mf.xc = 'b3lyp'
 13 mf.kernel()
 14 
 15 mytd = tddft.TDDFT(mf)
 16 mytd.kernel()
 17 mytd.analyze()
```
11から13行目で基底状態でのSCF計算を行います（必須）。
TD-DFT計算は、基底状態の電子構造（分子軌道係数）を用いて、線形近似により励起エネルギーを計算するからです。
15行目でTD-DFT計算を行う準備をして、16行目で実際の計算を行います。
そして17行目で簡単な解析を行います。
計算自体は、最後の三行を加えるだけです。

SCF計算の箇所は置いておいて、TD-DFT計算の結果以下の出力を得られます。

```
 99 ******** <class 'pyscf.tdscf.rks.TDDFT'> for <class 'pyscf.dft.rks.RKS'> ********
100 nstates = 3 singlet
101 wfnsym = None
102 conv_tol = 1e-09
103 eigh lindep = 1e-12
104 eigh level_shift = 0
105 eigh max_space = 50
106 eigh max_cycle = 100
107 chkfile = /data/home/nisimoto/lib/pyscf/test/test/excited/tmpnfe0x3qq
108 max_memory 4000 MB (current use 101 MB)
109 
110 
111 Excited State energies (eV)
112 [8.30427957 8.4707365  9.23016164]
113 
114 ** Singlet excitation energies and oscillator strengths **
115 Excited State   1:      8.30428 eV    149.30 nm  f=0.3512
116        8 -> 9        -0.70408
117 Excited State   2:      8.47074 eV    146.37 nm  f=0.0000
118        7 -> 9         0.70162
119 Excited State   3:      9.23016 eV    134.33 nm  f=0.0003
120        8 -> 10        0.70537
121 
122 ** Transition electric dipole moments (AU) **
123 state          X           Y           Z        Dip. S.      Osc.
124   1        -0.0000     -0.0000     -1.3139      1.7264      0.3512
125   2         0.0000      0.0000      0.0000      0.0000      0.0000
126   3        -0.0333     -0.0000      0.0000      0.0011      0.0003
127 
128 ** Transition velocity dipole moments (imaginary part, AU) **
129 state          X           Y           Z        Dip. S.      Osc.
130   1        -0.0000      0.0000     -0.4075      0.1661      0.3628
131   2         0.0000     -0.0000     -0.0000      0.0000      0.0000
132   3        -0.0356      0.0000     -0.0000      0.0013      0.0025
133 
134 ** Transition magnetic dipole moments (imaginary part, AU) **
135 state          X           Y           Z
136   1         0.0000     -0.0000      0.0000
137   2        -0.0000      0.0000      1.3958
138   3         0.0000      0.0000      0.0000
```
一番重要なのは、`mytd.analyze()`により得られる114から120行目でしょう。
励起エネルギー、そのエネルギーに対応する波長、振動子強度（*f*; oscillator strength）、
（おそらく）その励起状態で主要な電子配置が示されています。
例えば第一励起状態（S<sub>1</sub>）に関して言えば、
励起エネルギーが8.304 eV、波長が149.30 (\approx 1240/8.304)、振動子強度が0.3512、
最も主要な電子配置が8番目の軌道から9番目の軌道へと電子を励起する電子配置であると書いてあります（これらはどのような軌道でしょうか？）。
[実験](https://webbook.nist.gov/cgi/cbook.cgi?ID=C74851&Mask=400#UV-Vis-Spec)によると160から165 nm辺りの吸収があるため、やや励起エネルギーを過大評価している感じがします（が、こんなもんです）。
振動子強度は遷移のしやすさを示す指標です。
`f=0.3512`は他の状態に比べれば割と大きく、この遷移が吸収スペクトルで高い強度が現れそうだということが言えます。

TD-DFT計算の詳細に関しては、出力ファイルには何も書いてありませんが、大きな行列を対角化しています（Casida's equation）。
ethyleneのような小さな分子であればともかく、大きな分子では行列要素を全てメモリに格納することができません。
そこで、Davidson iterationというアルゴリズムを用います（K先生のnumpy_exercise参照）。
このアルゴリズムは、行列の行・列の長さに対応する固有値のうち、
値の小さいいくつか（デフォルトでは3状態ですが、例えば`mytd.nstates=5`で5状態を計算します）の固有値・固有ベクトルのみを計算します。
行列要素をメモリに格納することなく、大きな行列とベクトルのかけ算（ただし行列は保存せず、on-the-flyでかけ算を行います）・小さな部分空間（Krylov subspace）での対角化のみで計算できるので、大きな分子での計算も可能になります。

## EOM-CC計算

同じ分子を使って[EOM-CCの計算](https://sunqm.github.io/pyscf/cc.html)をしてみます。
より具体的にはEOM-CCSDと呼ばれる手法で、Hartree--Fockをベースとして一電子・二電子の励起電子配置のみを考えています。
名前の通り、精度的にはCCSDレベルとなります。

```python
  1 from pyscf import gto, scf, cc
  2 
  3 mol = gto.M(verbose=4,
  4             atom= [["C",(0.00000000, 0.00000000,-1.25818248)],
  5                    ["C",(0.00000000, 0.00000000, 1.25818248)],
  6                    ["H",(0.00000000, 1.74600192,-2.34319393)],
  7                    ["H",(0.00000000,-1.74600192,-2.34319393)],
  8                    ["H",(0.00000000, 1.74600192, 2.34319393)],
  9                    ["H",(0.00000000,-1.74600192, 2.34319393)]],
 10             basis="6-31G(d)",unit="Bohr")
 11 mf = scf.RHF(mol)
 12 mf.kernel()
 13 
 14 mycc = cc.RCCSD(mf)
 15 mycc.kernel()
 16 e_ip, c_ip = mycc.ipccsd(nroots=3)
 17 e_ea, c_ea = mycc.eaccsd(nroots=3)
 18 e_ee, c_ee = mycc.eeccsd(nroots=3)
```
14・15行目で基底状態のCCSD計算を行い、
16・17・18行目でionization potential (IP; 電子を一つ取り除く)、electron affinity (EA; 電子を一つ追加する)、electron excitation (EE; 電子励起をする)のEOM-CCSD計算を行います。
ここでは、最後の行の`e_ee, c_ee = mycc.eeccsd(nroots=3)`の結果が、上のTD-DFT計算に対応する行となります（が、tripletやspin-flipの結果が含まれるので、よく分かりません）。

とりあえず確認するべきは、一重項励起のエネルギーでしょう。
```
143 EOM-CCSD root 0 E = 0.3391302004691231  qpwt = 0.974217  conv = True
```
単位はHartreeなので、9.228 eVぐらいになります。
こちらも割と過大評価するようです。

***

基本的にEOM-CCの計算はTD-DFTに比して計算コストがかなり高いです。
その上、TD-DFTでもかなりの良い精度で計算ができるため、特に最近は励起状態計算と言えばTD-DFTというぐらいです。
しかし、TD-DFTはTD-DFTで汎関数依存性があるため、場合によっては大きく実験から外れる場合があります。
有名なのは、電子移動が伴う励起（例えばdonor-acceptor complexでの励起）は、長距離補正を行った汎関数を用いる必要があります。
ですが一方で、長距離補正を行った汎関数は、π-π*励起のエネルギーをかなり過大評価しやすいです。

励起状態で構造最適化をすることも可能です。
詳細は省きますが、例えばTD-B3LYPでは
```python
mf = dft.RKS(mol)
mf.xc = 'b3lyp'
mytd = tddft.TDDFT(mf)
mol_eq = optimize(mytd)
```
でできるようです。
励起状態で構造最適化し、その極小値での励起エネルギーは、（一重項の場合）蛍光のエネルギーに相当します。
三重項で同じ計算を行えば、燐光に相当します。

溶媒効果を取り入れてTD-DFT計算を行うことが可能です（PySCFができるかは分かりませんが）。
ですが、正しく自由エネルギーを計算するのはなかなか複雑です。

## 演習問題

- 上の分子をcc-pVTZ基底関数で計算して、実験で得られた吸収スペクトルの波長と比較してみましょう。
EOM-CCSD/cc-pVTZはそれなりに時間がかかります。
- TD-B3LYP/6-31G(d)で、ethyleneのS<sub>1</sub>での蛍光エネルギー（または波長）を計算してみましょう。
- TD-DFTでtrans/cis-azobenzeneのS<sub>0</sub>・S<sub>1</sub>のエネルギーを計算してみてください。
適当に実験値（吸収・蛍光）を拾ってきて、比較してみると良いでしょう。