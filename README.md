# 鋭角 30° のひし形におけるベルマンの森の問題：最短脱出経路の初等的証明

*Bellman's lost-in-a-forest problem for the rhombus with a 30° angle: an elementary proof of the shortest escape path*

著者 / Author: Takeru Amano（独立研究者 / Independent Researcher），ORCID: [0009-0001-0309-1142](https://orcid.org/0009-0001-0309-1142)，連絡先 / Contact: amanotakeru.ta@gmail.com

公開版 / Published version（英語版 / English）: alphaXiv, AI Track, 2026-12-28, [doi:10.83249/g454-pq85](https://doi.org/10.83249/g454-pq85), <https://www.alphaxiv.org/abs/2612.bellman-forest-rhombus-30>

一辺 1，鋭角 30° のひし形の森について，最短脱出経路の長さが √6−√2 = 1.0352761804… であることを証明する論文の原稿である．日本語版と英語版の内容は同じである．

**状態：プレプリント．人間の専門家による査読を受けていない．** *(Preprint; not reviewed by a human expert.)*

証明の導出と原稿の作成では，AI（Anthropic の Claude）が主要な役割を果たした．使用した AI の詳細と，人間と AI の役割の分担は，論文の第 8 節に記す． *(AI (Claude by Anthropic) played the main role in deriving the proof and in preparing the manuscript; the details are given in Section 8 of the paper.)*

## ファイル / Files

| ファイル | 内容 |
|---|---|
| `bellman-rhombus30-ja.pdf` / `.tex` | 日本語版 |
| `bellman-rhombus30-en.pdf` / `.tex` | 英語版 *(English version)* |
| `common/author.tex` | 著者名，所属，ORCID，連絡先，日付（両言語版に共通） |
| `common/references.tex` | 参考文献（両言語版に共通） |
| `common/preamble.tex`, `common/figure-style.tex` | パッケージ，記号，図の書式 |
| `figures/` | 図 1–5（TikZ．両言語版に共通） |
| `check/check_proof.py` | 論文の主張を乱数と数式処理で検算するプログラム（任意．証明には用いない） |

## PDF の作成 / Building

TeX Live 2023 以降の LuaLaTeX を用いる（Overleaf では，コンパイラを LuaLaTeX に設定する）．

```sh
latexmk -lualatex bellman-rhombus30-ja.tex
latexmk -lualatex bellman-rhombus30-en.tex
```

作成される PDF は，長期保存用の規格 PDF/A-2b に適合し，使用するフォントをすべて埋め込む．

検算プログラムの実行には，Python 3，NumPy，SymPy が必要である．

```sh
python3 check/check_proof.py
```

## ライセンス / License

この一式は，[Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/) のもとで提供する．全文は `LICENSE.txt` に収める． *(This package is provided under CC BY 4.0; the full text is in `LICENSE.txt`.)*
