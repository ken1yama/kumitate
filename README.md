# Kumitate

**Kumitate** (組立, "assembly") is a molecular model builder for quantum-chemistry input files. It works in a similar way to GaussView. The whole app is one HTML file that runs in the browser: nothing to install, and no data leaves your computer.

**Open the app:** https://ken1yama.github.io/kumitate/

To use it offline, download [`index.html`](index.html) and open it in Chrome, Edge or Firefox (Windows, Linux or macOS).

[日本語の説明は下にあります](#日本語)

## Features

- **Build and edit**
  - Place elements and fragments: rings (including cyclooctatetraene and Zn porphyrin / Zn phthalocyanine), common substituents (alkyl, TIPS, OAc, …) and ligands.
  - Grow from an H atom.
  - Fuse a ring onto a bond so that the two rings share an edge (benzene → naphthalene, benzothiophene, tetralin, benzoporphyrin…).
  - Set bond lengths, angles and dihedrals.
  - Add or remove hydrogens (all, or only on the selected atoms); re-place the H of selected atoms with a chosen hybridisation (sp³/sp²/sp) and number.
  - Rebuild bonds from distances and assign bond orders (double, triple, aromatic) from bond lengths and heavy-atom angles, so wrong or missing H do not matter; also done when opening .xyz, .log and .cif files. Alternatively from the H count, or keep the orders. Atoms left short of their valence (ions, radicals, missing H) are reported.
  - Replace an element; its hydrogens are reset to the chosen geometry (CH₃ → Cl gives Cl, not ClH₃).
  - Clean up only the distorted parts of a structure.
  - Undo and redo.
- **Structure from a drawing:** draw a structural formula or type SMILES, then get a 3D structure (OpenChemLib). It tries several conformers and keeps the best one.
- **Symmetry:** find the point group with an adjustable tolerance, symmetrize, and put the molecule in the Gaussian standard orientation.
- **Coordinates:**
  - Rotate, invert or mirror the molecule.
  - Move the origin to the centroid.
  - Align two atoms along Z, or fit a least-squares plane to XY.
  - Move, rotate or copy the selected part by numbers: shift by a distance and/or rotate by an angle about an axis (X/Y/Z, the part's plane normal or long/short in-plane axis, two atoms, the screen axes or any vector), for example to stack a dimer 3.4 Å apart and twist it. Copies can be stepped (k-th copy rotated k × angle and shifted k × distance).
- **NICS:** place ghost atoms (Bq) for NICS calculations.
  - Single points: NICS(0), NICS(±1) and all rings.
  - NICS-Z scans and NICS-XY scans.
  - 2D grids, optionally reduced by the molecule's point-group symmetry.
- **Freeze:** set the −1 flag for optimization, for example to fix all non-H atoms of a crystal structure.
- **Files**
  - Opens `.gjf` `.com` `.xyz` `.mol` `.sdf` `.cif` and Gaussian `.log` / `.out` files (it reads the last geometry).
  - Saves `.gjf` with the route, charge, multiplicity, Link 0 and title, and optionally `geom=connectivity`.
  - Saves `.xyz` and `.mol` with a comment line.
  - Saves PNG images.
- **View:** look along ±X/Y/Z, turn the view by 90°, select by fragment, and invert the selection (Ctrl+I).
- **English / Japanese UI.** Press `?` in the app to see all controls and shortcuts.

## Related tools (same author, run in the browser)

| Tool | What it does | |
|---|---|---|
| Gaussian / ORCA Output Parser | Energies, imaginary frequencies, point groups and more in one table, saved as CSV | [App](https://ken1yama.github.io/gaussian-orca-parser/) · [GitHub](https://github.com/ken1yama/gaussian-orca-parser) |
| TDDFT Spectrum Viewer | TD-DFT transitions and UV-Vis spectra | [App](https://ken1yama.github.io/tddft-spectrum-viewer/) · [GitHub](https://github.com/ken1yama/tddft-spectrum-viewer) |
| Gaussian16 → XYZ Converter | Coordinates from outputs, converted to XYZ and shown in 3D | [App](https://ken1yama.github.io/gaussian-xyz-converter/) · [GitHub](https://github.com/ken1yama/gaussian-xyz-converter) |

More tools: https://ken1yama.github.io/software.html

## Building from source

`index.html` is built from the files in `src/`. You need Node.js 18 or later.

```sh
npm install
npm run build     # -> dist/index.html
npm run pages     # also writes index.html at the repository root (the file GitHub Pages serves)
```

| Path | Contents |
|---|---|
| `src/template.html` | Page layout and styles. `/*CORE*/`, `/*UI*/` and the other markers are where the build inserts the scripts |
| `src/core.js` | Molecule model, file formats, symmetry, geometry and NICS point generation (no DOM; runs in Node too) |
| `src/ui.js` | User interface and 3D view (three.js) |
| `src/sketch.js` | Structure sketcher and SMILES → 3D (OpenChemLib) |
| `src/cif.js` | CIF reader |
| `src/i18n.js`, `gen/en.json` | English translations. The Japanese text in the sources is the key. `npm run i18n` checks for missing or unused entries |
| `gen/data.json` | Element data and fragment geometries. It was made with `gen/gen.py`, which needs Python with ASE, RDKit and NumPy; you only need that script to regenerate the data |

## Tests

```sh
npm run test:core   # Node only: core.js and cif.js
npm test            # also drives the built page in headless Chrome (puppeteer-core)
```

The browser tests look for Chrome or Chromium in the usual places. Set the `CHROME` environment variable to use another binary. Screenshots are written to the system temp folder.

## License

[MIT](LICENSE) © Ken-ichi Yamashita

The built file includes three.js (MIT) and OpenChemLib (BSD-3-Clause); see [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).

---

## 日本語

**Kumitate（組立）** は、量子化学計算のインプットを作るための分子モデリングツールです。GaussView に近い操作で使えます。1 つの HTML ファイルだけで動き、インストールは不要で、データが外部に送られることもありません。

**アプリを開く:** https://ken1yama.github.io/kumitate/

オフラインで使う場合は [`index.html`](index.html) をダウンロードし、Chrome・Edge・Firefox で開いてください（Windows・Linux・macOS）。

### 主な機能

- **作成・編集**
  - 元素やフラグメント（環〔シクロオクタテトラエン、Zn ポルフィリン、Zn フタロシアニンを含む〕・よく使う置換基〔アルキル・TIPS・OAc など〕や配位子）を置く。
  - H から伸ばす。
  - 結合に環を縮環する（辺を共有させる。ベンゼン → ナフタレン、ベンゾチオフェン、テトラリン、ベンゾポルフィリンなど）。
  - 結合長・角度・二面角を設定する。
  - 水素を付加・削除する（全体、または選択した原子だけ）。選択した原子の H を、混成（sp³/sp²/sp）と数を指定して付け直す。
  - 距離から結合を作り直し、結合次数（二重・三重・芳香族）を結合距離と重原子の角度から付ける（H の間違い・不足に左右されない。.xyz・.log・.cif を開いたときも同様）。H の数から決める方法、次数を残す方法も選べる。原子価を満たせない原子（イオン・ラジカル・H の不足）は知らせる。
  - 元素を置き換える。その原子の H は選んだ配位形に合わせて付け直す（CH₃ → Cl で ClH₃ にならない）。
  - 崩れた部分だけを整える。
  - 元に戻す・やり直す。
- **構造式 → 3D:** 構造式を描くか SMILES を入力すると 3D 構造を作ります（OpenChemLib）。複数の配座を試し、最も良いものを使います。
- **対称性:** 許容誤差を変えて点群を判定し、対称化し、Gaussian の標準配向にします。
- **座標**
  - 回転・反転・鏡映。
  - 重心を原点に合わせる。
  - 2 原子を Z 軸に、最小二乗平面を XY 面に合わせる。
  - 選択した部分を数値で移動・回転・複製する。距離と、軸（X/Y/Z、面の法線・面内の長軸と短軸、2 原子、画面の軸、任意のベクトル）まわりの角度を指定します（二量体を 3.4 Å 離して重ね、ねじる、など）。複製は k 個目を k × 角度回して k × 距離ずらします。
- **NICS:** NICS 計算用のゴースト原子（Bq）を置きます。
  - 1 点：NICS(0)、NICS(±1)、全環。
  - NICS-Z scan と NICS-XY scan。
  - 2D グリッド（分子の点群で対称な点を省くこともできます）。
- **固定:** 構造最適化の −1 フラグを付けます（結晶構造の H 以外を固定する、など）。
- **ファイル**
  - `.gjf` `.com` `.xyz` `.mol` `.sdf` `.cif` と Gaussian の `.log` / `.out`（最後の構造）を開けます。
  - `.gjf` はルート・電荷・多重度・Link 0・タイトルを設定して保存できます。`geom=connectivity` は選択式です。
  - `.xyz` と `.mol` はコメント行付きで保存できます。
  - PNG 画像も保存できます。
- **表示:** ±X/Y/Z 方向から見る、90° 回す、置換基単位で選択する、選択を反転する（Ctrl+I）。
- **英語・日本語の切り替え。** アプリ内で `?` を押すと、操作とショートカットの一覧が出ます。

ビルド・テスト・関連ツールについては上の英語の説明を見てください。ライセンスは [MIT](LICENSE) です。
