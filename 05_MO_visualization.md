# 分子軌道の可視化

分子軌道の可視化を行います。
[一点計算](01_sp_input)のところでご紹介したとおり、分子軌道（ ![f1]）は基底関数（原子軌道）（![f2]）の線形結合により表されます。

![f3] (Szabo: 式(3.133))

![f4]は分子軌道係数です。詳しくはSzabo: Sec.3.4.2や3.5.1をご参照ください。
今回可視化するのは分子軌道（ ![f1]）のことです。
原子軌道と混同しないでください。
また、ここでは直交した分子軌道（canonical molecular orbitalとも呼ばれる）を可視化します。
他にも[局在軌道](https://sunqm.github.io/pyscf/lo.html)（localized orbital）を可視化することも可能ですが、機会があれば書きます。

とりあえず、ここではethylene (C<sub>2</sub>H<sub>4</sub>)の最高占有軌道(HOMO; highest occupied molecular orbital)と最低非占有軌道(LUMO; lowest unoccupied molecular orbital)の分子軌道を描いてみます。
なお、ここで描きたい軌道は、実際には必ずしもHOMO/LUMOであるかは自明ではありません（6-31G(d)の場合はたまたま？そうなります）。
正しくは、π軌道とπ*軌道を描きたいです。
可視化ソフトウェア（[VMD](https://www.ks.uiuc.edu/Research/vmd/)や[Avogadro](https://avogadro.cc/)など）はインストール済みとします。
私は[Chemcraft](https://www.chemcraftprog.com/)を用いています。

HOMO: <img src="https://pbs.twimg.com/media/EV5IDfdUcAADWOY.png" width="128">

LUMO: <img src="https://pbs.twimg.com/media/EV5IEVPVcAAc2ag.png" width="128">

まずはエチレンを(R)HF/6-31G(d)レベルで構造最適化してみてください。
エネルギーは-78.0313607728 hartreeぐらい（数値誤差や収束判定により多少の誤差が出ます）になると思われますので、正しいか確認してください。
きちんと考えているとおりの構造になるでしょうか。
ちなみに、PySCFはspherical harmonicsな(?)基底関数（d軌道に5つの軌道を用いる）を用いますが、
ソフトウェアによってはデフォルトでCartesianな基底関数（d軌道に6つの軌道を用いる）を用いる場合があります。
同じ計算をしているつもりでも結果がわずかに変わる可能性があるので、注意してください。

分子軌道を可視化するには、まず描きたい分子軌道の番号を知る必要があります。
今回の場合、ethyleneの電子数は16とわかるので、HOMOは8番目の分子軌道、LUMOは9番目の分子軌道となります。
場合によっては、分子軌道係数`mo_coeff`を出力して「数値から分子軌道を推測する」ということが必要かもしれません（が、現実的にはcubeファイルを出力して、目で見て判断する方が楽です）。

分子軌道の番号が分かったら、次は「cubeファイル」を出力します。
入力ファイルは以下のような感じになります。

```python
  1 from pyscf import gto, scf
  2 from pyscf.geomopt.berny_solver import optimize
  3 from pyscf.tools import cubegen
  4 
  5 mol = gto.M(verbose=4,
  6             atom= [["C",( 6.00888796e-13,-5.21236125e-14,-1.27727822e+00)],
  7                    ["C",(-5.73985844e-13, 1.59017062e-14, 1.21246132e+00)],
  8                    ["H",(-2.61455155e-13, 1.72747100e+00,-2.34915037e+00)],
  9                    ["H",(-6.70150000e-14,-1.72747100e+00,-2.34915037e+00)],
 10                    ["H",( 2.48003679e-13, 1.72747100e+00, 2.28433346e+00)],
 11                    ["H",( 5.35635242e-14,-1.72747100e+00, 2.28433346e+00)]],
 12             basis="6-31G(d)",unit="Bohr")
 13 mf = scf.RHF(mol)
 14 mf.kernel()
 15 
 16 print(mf.mo_coeff)
 17 
 18 cubegen.orbital(mol, 'ethylene_HOMO.cube', mf.mo_coeff[:,7]) # 8th orbital
 19 cubegen.orbital(mol, 'ethylene_LUMO.cube', mf.mo_coeff[:,8]) # 9th orbital
```
3行目は「cubegen」というツールを使うために必要で、
18・19行目が実際にcubeファイルを出力する行となります。
`unit="Bohr"`を付けていることと、一度エネルギーを計算（すなわち分子軌道係数を得る）していることに注意してください。

18行目の`mf.mo_coeff[:,7]`で、8番目の軌道を出力していることに注意してください。
Pythonの配列はゼロから始まるためです。
上記の入力ファイルでPySCFの計算を行うと、そのディレクトリ（フォルダ）に`ethylene_HOMO.cube`と`ethylene_LUMO.cube`というファイルが生成されるはずです。
```
[nisimoto@yn1 aaa]$ cat MO.py 
from pyscf import gto, scf
...（上のファイルと同じなので省略）
[nisimoto@yn1 aaa]$ python3 MO.py > MO.out
[nisimoto@yn1 aaa]$ ls
ethylene_HOMO.cube  ethylene_LUMO.cube  MO.out  MO.py
```

この新しく作成されたファイルを、可視化ソフトウェアに読み込ませることにより、分子軌道を見ることができます。
実際の可視化の方法は、ソフトウェアにより違うので何とも言えません。
大抵はマニュアルに書いてあると思うので、調べてください。

ここではπ軌道とπ*軌道を見つける作業を行いました。
いつになるかは分かりませんが、今後multiconfiguration SCF（あるいはcomplete active space SCF）といった計算を行う際に、これらの軌道を見つけて、軌道の順番を変えてから計算を行うという作業が必要になります。
今回はその準備を兼ねています。

## 演習問題

- 同じく、cc-pVDZとaug-cc-pVDZという基底関数を用いて、それぞれethyleneのHOMOとLUMOをプロットしてみましょう。
cc-pVDZを用いた場合には、先ほどと同じように8番目と9番目の軌道で良いかもしれません。
一方、aug-cc-pVDZの場合は、どのあたりまで軌道をチェックする必要があるでしょうか。
- 同様に、HF/6-31G(d)かHF/cc-pVDZレベルで1,3-butadiene (C<sub>4</sub>H<sub>6</sub>)と1,3,5-hexatriene (C<sub>6</sub>H<sub>8</sub>)のπ軌道とπ*軌道をプロットしてみましょう。
すべてE体？（ジグザグ）で良いです。

[f1]: http://chart.apis.google.com/chart?cht=tx&chl=\psi_i
[f2]: http://chart.apis.google.com/chart?cht=tx&chl=\chi_\mu
[f3]: http://chart.apis.google.com/chart?cht=tx&chl={\displaystyle\psi_i=\sum_\mu{\chi}_{\mu}C_{{\mu}i}}
[f4]: http://chart.apis.google.com/chart?cht=tx&chl={\displaystyle{C}_{{\mu}i}}
