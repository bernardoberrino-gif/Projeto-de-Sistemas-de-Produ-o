#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
eox_planta_pdf.py
=================
Planta baixa 2D cotada (PDF vetorial) dos layouts AS-IS e TO-BE da linha EOX.

A planta não é redesenhada à mão: ela sai do mesmo modelo B-Rep do
``eox_cad.py`` (que por sua vez lê a simulação ``eox_simulacao.py``). As linhas
dos equipamentos, paredes, colunas e posições de palete são a projeção
ortogonal superior do modelo 3D com remoção de linhas ocultas (HLR do
OpenCASCADE). As cotas, a tabela de equipamentos e o carimbo são gerados a
partir dos mesmos parâmetros e da posição calculada de cada nó do layout.

Saída (pasta ``resultados/planta_2d/``)
---------------------------------------
* ``eox_planta_2d.pdf``        — 2 folhas A1, escala 1:100 (AS-IS e TO-BE);
* ``eox_planta_2d_asis.png`` e ``eox_planta_2d_tobe.png`` — prévias.

Uso
---
    conda install -c conda-forge pythonocc-core=7.8.1 simpy numpy matplotlib
    python eox_planta_pdf.py

Unidades: milímetros. Cotas em mm, sem separador de milhar (NBR 10126).
"""
from __future__ import annotations

import argparse
import datetime as dt
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle  # noqa: E402
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve  # noqa: E402
from OCC.Core.GCPnts import GCPnts_QuasiUniformDeflection  # noqa: E402
from OCC.Core.GeomAbs import GeomAbs_Line  # noqa: E402
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt  # noqa: E402
from OCC.Core.HLRAlgo import HLRAlgo_Projector  # noqa: E402
from OCC.Core.HLRBRep import HLRBRep_Algo, HLRBRep_HLRToShape  # noqa: E402
from OCC.Core.TopAbs import TopAbs_EDGE  # noqa: E402
from OCC.Core.TopExp import TopExp_Explorer  # noqa: E402
from OCC.Core.TopoDS import topods  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eox_cad as cad  # noqa: E402
import eox_simulacao as sim  # noqa: E402

# =============================================================================
# 1. FOLHA E ESTILO (NBR 10068 / 8403 / 10126)
# =============================================================================
ESCALA = 100                          # 1:100
FOLHA = (841.0, 594.0)                # A1 paisagem (mm)
MARGEM_ESQ, MARGEM = 25.0, 10.0       # margem esquerda maior (encadernação)
ORIGEM = (62.0, 100.0)                 # posição (mm na folha) do canto (0, 0) do galpão
COL_DIR = 724.0                       # início da coluna de legenda/tabela/carimbo (mm na folha)

MM_PT = 72 / 25.4                     # 1 mm em pontos tipográficos
LW_GROSSA = 0.50 * MM_PT              # contornos de paredes e do galpão
LW_MEDIA = 0.35 * MM_PT               # equipamentos
LW_FINA = 0.18 * MM_PT                # cotas, eixos, posições de palete
TXT_COTA = 2.5 * MM_PT                # altura de texto 2,5 mm
TXT_ROT = 3.0 * MM_PT
TXT_TIT = 5.0 * MM_PT

PRETO = "#111111"
CINZA = "#6b6f76"
COR_COTA = "#1b1b1b"
COR_BUFFER = "#b8860b"
COR_FLUXO = {"6N": "#2a6fd6", "7C": "#d64545", "7D": "#1f9a55", None: "#8a6d00"}
COR_ZONA = {"6N": "#eef3fb", "7C": "#fbefef", "7D": "#eef7f1"}

# Categorias do modelo 3D que entram na projeção e com que traço
GRUPOS_HLR = [
    ({"estrutura"}, PRETO, LW_GROSSA),
    ({"bancada", "maquina", "ferramental", "produto"}, PRETO, LW_MEDIA),
    ({"buffer"}, COR_BUFFER, LW_FINA),
    ({"estoque"}, CINZA, LW_FINA),
]


def p2d(x_folha: float, y_folha: float) -> tuple[float, float]:
    """Converte mm na folha para mm reais (coordenadas do galpão)."""
    return (x_folha - ORIGEM[0]) * ESCALA, (y_folha - ORIGEM[1]) * ESCALA


def papel(d: float) -> float:
    """Distância em mm na folha -> mm reais."""
    return d * ESCALA


# =============================================================================
# 2. PROJEÇÃO HLR DO MODELO B-REP
# =============================================================================
def _polilinhas(forma) -> list[list[tuple[float, float]]]:
    linhas = []
    if forma is None or forma.IsNull():
        return linhas
    exp = TopExp_Explorer(forma, TopAbs_EDGE)
    while exp.More():
        aresta = topods.Edge(exp.Current())
        c = BRepAdaptor_Curve(aresta)
        if c.GetType() == GeomAbs_Line:
            a, b = c.Value(c.FirstParameter()), c.Value(c.LastParameter())
            linhas.append([(a.X(), a.Y()), (b.X(), b.Y())])
        else:
            d = GCPnts_QuasiUniformDeflection(c, 3.0)
            if d.IsDone() and d.NbPoints() > 1:
                linhas.append([(d.Value(i).X(), d.Value(i).Y()) for i in range(1, d.NbPoints() + 1)])
        exp.Next()
    return linhas


def vista_superior(formas) -> list[list[tuple[float, float]]]:
    """Arestas visíveis (vivas, silhuetas e de concordância) vistas de cima."""
    if not formas:
        return []
    algo = HLRBRep_Algo()
    algo.Add(cad.composto(formas))
    algo.Projector(HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0))))
    algo.Update()
    algo.Hide()
    h = HLRBRep_HLRToShape(algo)
    linhas = []
    for comp in (h.VCompound(), h.OutLineVCompound(), h.Rg1LineVCompound()):
        linhas += _polilinhas(comp)
    return linhas


# =============================================================================
# 3. COTAS
# =============================================================================
class Cotador:
    """Cotas lineares horizontais e verticais com traço oblíquo (NBR 10126)."""

    def __init__(self, ax) -> None:
        self.ax = ax

    def _linha(self, xs, ys, lw=LW_FINA, cor=COR_COTA, **kw):
        self.ax.plot(xs, ys, color=cor, lw=lw, solid_capstyle="butt", **kw)

    def _traco(self, x: float, y: float) -> None:
        t = papel(1.3)
        self._linha([x - t, x + t], [y - t, y + t], lw=LW_FINA * 1.8)

    def horizontal(self, xs: list[float], y_cota: float, y_refs: list[float] | None = None) -> None:
        """Cota em cadeia ao longo de x. y_refs: y do ponto cotado de cada x (para a
        linha de chamada); se None, a chamada é curta."""
        xs = list(xs)
        y_refs = y_refs or [y_cota] * len(xs)
        sobra, folga = papel(2.0), papel(1.5)
        for x, yr in zip(xs, y_refs):
            if abs(yr - y_cota) > folga:
                s = 1 if y_cota > yr else -1
                self._linha([x, x], [yr + s * folga, y_cota + s * sobra])
            else:
                self._linha([x, x], [y_cota - sobra, y_cota + sobra])
        self._linha([xs[0], xs[-1]], [y_cota, y_cota])
        alt = 0
        for a, b in zip(xs, xs[1:]):
            self._traco(a, y_cota)
            self._traco(b, y_cota)
            txt = f"{round(b - a):d}"
            larg_txt = papel(len(txt) * 1.55 + 1.0)
            if b - a >= larg_txt:
                self.ax.text((a + b) / 2, y_cota + papel(0.7), txt, ha="center", va="bottom",
                             fontsize=TXT_COTA, color=COR_COTA)
            else:   # segmento curto: texto deslocado acima, alternando
                alt += 1
                dy = papel(0.7 + (alt % 2) * 3.0)
                self.ax.text((a + b) / 2, y_cota + dy, txt, ha="center", va="bottom", fontsize=TXT_COTA * 0.9,
                             color=COR_COTA)

    def vertical(self, ys: list[float], x_cota: float, x_refs: list[float] | None = None) -> None:
        ys = list(ys)
        x_refs = x_refs or [x_cota] * len(ys)
        sobra, folga = papel(2.0), papel(1.5)
        for y, xr in zip(ys, x_refs):
            if abs(xr - x_cota) > folga:
                s = 1 if x_cota > xr else -1
                self._linha([xr + s * folga, x_cota + s * sobra], [y, y])
            else:
                self._linha([x_cota - sobra, x_cota + sobra], [y, y])
        self._linha([x_cota, x_cota], [ys[0], ys[-1]])
        alt = 0
        for a, b in zip(ys, ys[1:]):
            self._traco(x_cota, a)
            self._traco(x_cota, b)
            txt = f"{round(b - a):d}"
            larg_txt = papel(len(txt) * 1.55 + 1.0)
            if b - a >= larg_txt:
                self.ax.text(x_cota - papel(0.7), (a + b) / 2, txt, ha="right", va="center", rotation=90,
                             rotation_mode="anchor", fontsize=TXT_COTA, color=COR_COTA,
                             transform_rotates_text=False)
            else:
                alt += 1
                dx = papel(0.7 + (alt % 2) * 3.0)
                self.ax.text(x_cota - dx, (a + b) / 2, txt, ha="right", va="center", rotation=90,
                             rotation_mode="anchor", fontsize=TXT_COTA * 0.9, color=COR_COTA)


def _unicos(vals: list[float], tol: float = 1.0) -> list[float]:
    out: list[float] = []
    for v in sorted(vals):
        if not out or v - out[-1] > tol:
            out.append(v)
    return out


# =============================================================================
# 4. DESENHO DE UMA FOLHA
# =============================================================================
def equipamentos(cena: cad.Cena) -> list[dict]:
    """Lista de equipamentos com dimensões e posição do centro (para a tabela)."""
    lst = []
    for est in sim.ESTACOES:
        no = cena.nos[est]
        if est in cad.CELULAS:
            x = no.x0
            for nome, comp, larg, alt, _ in cad.CELULAS[est]:
                lst.append({"cod": est, "nome": nome.split(" · ")[0], "c": comp, "l": larg, "a": alt,
                            "x": x + comp / 2, "y": no.y, "linha": no.linha})
                x += comp + cad.TRANSPORTADOR
        else:
            lst.append({"cod": est, "nome": "bancada manual", "c": no.comp, "l": no.larg, "a": 900,
                        "x": no.x, "y": no.y, "linha": no.linha})
    for linha in cad.BAIAS:
        k = cena.nos[f"KIT-{linha}"]
        lst.append({"cod": f"KIT-{linha}", "nome": f"área de kits, {k.n_buffer} pos.", "c": k.comp, "l": k.larg,
                    "a": None, "x": k.x, "y": k.y, "linha": linha})
    c = cena.nos["CONSOLIDACAO"]
    lst.append({"cod": "CONSOL.", "nome": "consolidação", "c": c.comp, "l": c.larg, "a": None,
                "x": c.x, "y": c.y, "linha": None})
    return lst


def desenhar_folha(cena: cad.Cena, chave: str, n_folha: int, n_total: int):
    fig = plt.figure(figsize=(FOLHA[0] / 25.4, FOLHA[1] / 25.4))
    # eixo em mm reais (desenho) e eixo em mm de folha (moldura, carimbo)
    ax = fig.add_axes([0, 0, 1, 1])
    x0, y0 = p2d(0, 0)
    x1, y1 = p2d(*FOLHA)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.axis("off")
    af = fig.add_axes([0, 0, 1, 1], facecolor="none")
    af.set_xlim(0, FOLHA[0])
    af.set_ylim(0, FOLHA[1])
    af.axis("off")
    af.set_zorder(5)

    GX, GY = cad.GALPAO_X, cad.GALPAO_Y
    cen = cena.cen

    # ---- zonas de piso e corredores --------------------------------------------
    for linha, (ya, yb) in cad.BAIAS.items():
        ax.add_patch(Rectangle((1_000, ya), cad.X_FIM_CORREDOR - 1_000, yb - ya, fc=COR_ZONA[linha], ec="none", zorder=0))
    for ya, yb in cad.CORREDORES:
        ax.add_patch(Rectangle((1_000, ya), cad.X_FIM_CORREDOR - 1_000, yb - ya, fc="none", ec="#d4a800",
                               lw=LW_FINA, ls=(0, (6, 3)), zorder=1))
        ax.text(cad.X_AREA_KIT - 2_000, (ya + yb) / 2, f"CORREDOR DE EMPILHADEIRA — LARGURA {yb - ya:d}",
                ha="right", va="center", fontsize=TXT_COTA, color="#8a6d00", zorder=3)
    xc0, xc1 = cad.ZONA_CONSOLIDACAO
    ax.add_patch(Rectangle((xc0, 2_000), xc1 - xc0, 38_000, fc="#f6f4ea", ec="#d4a800", lw=LW_FINA, zorder=0))

    # ---- eixos das colunas -------------------------------------------------------
    eixos_x = list(range(cad.PASSO_COLUNAS, GX, cad.PASSO_COLUNAS))
    for k, x in enumerate(eixos_x):
        ax.plot([x, x], [-papel(9), GY + papel(9)], color=CINZA, lw=LW_FINA * 0.8, ls=(0, (12, 3, 2, 3)), zorder=1)
        for yb in (-papel(13), GY + papel(13)):
            ax.add_patch(plt.Circle((x, yb), papel(3.6), fc="white", ec=CINZA, lw=LW_FINA, zorder=4))
            ax.text(x, yb, str(k + 1), ha="center", va="center", fontsize=TXT_COTA * 1.1, color=CINZA, zorder=5)

    # ---- projeção HLR do modelo 3D ----------------------------------------------
    for cats, cor, lw in GRUPOS_HLR:
        linhas = vista_superior([p.forma for p in cena.pecas if p.categoria in cats])
        ax.add_collection(LineCollection(linhas, colors=cor, linewidths=lw, zorder=3, capstyle="round"))
    ax.add_patch(Rectangle((0, 0), GX, GY, fc="none", ec=PRETO, lw=LW_GROSSA * 1.4, zorder=4))

    # ---- fluxo de materiais -------------------------------------------------------
    for (a, b), rota in cena.rotas.items():
        linha = cena.nos[a].linha or cena.nos[b].linha
        xs, ys = zip(*rota)
        ax.plot(xs[:-1] + (xs[-1],), ys, color=COR_FLUXO[linha], lw=LW_FINA * 2.2, alpha=0.75, zorder=2,
                solid_joinstyle="miter")
        ax.add_patch(FancyArrowPatch(rota[-2], rota[-1], arrowstyle="-|>", mutation_scale=9,
                                     color=COR_FLUXO[linha], lw=0, alpha=0.9, zorder=2, shrinkA=0, shrinkB=0))

    # ---- rótulos dos equipamentos -------------------------------------------------
    for est in sim.ESTACOES:
        no = cena.nos[est]
        if est in cad.CELULAS:
            x = no.x0
            for nome, comp, larg, alt, _ in cad.CELULAS[est]:
                ax.text(x + comp / 2, no.y + papel(0.8), nome.split(" · ")[0], ha="center", va="bottom",
                        fontsize=TXT_COTA, color=PRETO, zorder=6)
                ax.text(x + comp / 2, no.y - papel(0.8), f"{comp}×{larg}", ha="center", va="top",
                        fontsize=TXT_COTA * 0.9, color=CINZA, zorder=6)
                x += comp + cad.TRANSPORTADOR
            ax.text(no.x, no.y + no.larg / 2 + papel(2.0), f"{est} — célula automática", ha="center", va="bottom",
                    fontsize=TXT_ROT, weight="bold", color=PRETO, zorder=6,
                    bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.85))
        else:
            lado = no.lado_operador
            y_txt = no.y - lado * (no.larg / 2 + papel(1.6))
            va = "top" if lado > 0 else "bottom"
            ax.text(no.x, y_txt, f"{est}  {round(no.comp)}×{round(no.larg)}", ha="center", va=va,
                    fontsize=TXT_ROT * 0.85, weight="bold", color=PRETO, zorder=6,
                    bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.85))
            # posição do operador (círculo tracejado do lado de trabalho)
            yo = no.y + lado * (no.larg / 2 + cad.DIST_OPERADOR)
            ax.add_patch(plt.Circle((no.x, yo), 300, fc="none", ec=CINZA, lw=LW_FINA, ls=(0, (2, 1.5)), zorder=3))
    for linha in cad.BAIAS:
        k = cena.nos[f"KIT-{linha}"]
        ax.text(k.x0, k.y - k.larg / 2 - papel(1.2), f"ÁREA DE KITS {linha} — {k.n_buffer} posições",
                ha="left", va="top", fontsize=TXT_COTA, color=PRETO, zorder=6)
        e = cena.nos[f"ENT-{linha}"]
        ax.text(e.x, e.y - papel(19), f"RECEB. {linha}", ha="center", va="top", fontsize=TXT_COTA, color=PRETO, zorder=6)
    for linha, (ya, yb) in cad.BAIAS.items():
        ax.text(1_400, ya + papel(2.0), cad.NOME_LINHA[linha].upper(), ha="left", va="bottom", fontsize=TXT_ROT,
                weight="bold", color=COR_FLUXO[linha], zorder=6)
    ax.text((xc0 + xc1) / 2, 2_000 + papel(4), "ZONA DE CONSOLIDAÇÃO\nE EXPEDIÇÃO", ha="center", va="bottom",
            fontsize=TXT_ROT, weight="bold", color="#8a6d00", zorder=6, linespacing=1.3)
    ax.text((xc0 + xc1) / 2, cena.nos["CONSOLIDACAO"].y + papel(15), "cabine de referência", ha="center",
            fontsize=TXT_COTA, color=CINZA, zorder=6)

    # ---- cotas ----------------------------------------------------------------------
    ct = Cotador(ax)
    # externas: galpão, eixos e faixas
    ct.horizontal([0] + eixos_x + [GX], -papel(26), [0] * (len(eixos_x) + 2))
    ct.horizontal([0, GX], -papel(36), [0, 0])
    ct.horizontal([0, 1_000, cad.X_AREA_KIT, cad.X_FIM_CORREDOR, xc0, xc1, GX], GY + papel(24),
                  [GY] * 7)
    faixas_y = [0]
    for linha in ("7D", "7C", "6N"):
        faixas_y += list(cad.BAIAS[linha])
    faixas_y += [GY]
    ct.vertical(_unicos(faixas_y), -papel(22), [0] * len(_unicos(faixas_y)))
    ct.vertical([0, GY], -papel(34), [0, 0])
    ys_col = [0, 500] + list(range(8_400, GY - 4_000, 8_400)) + [GY - 650, GY]
    ct.vertical(ys_col, GX + papel(10), [GX] * len(ys_col))
    ax.text(GX + papel(12.5), GY / 2, "eixos das colunas HEB 300", rotation=90, ha="left", va="center",
            fontsize=TXT_COTA, color=CINZA)

    # internas: posição dos equipamentos ao longo de cada baia (cadeia em x)
    for linha, (ya, yb) in cad.BAIAS.items():
        nos = [n for n in cena.nos.values() if n.linha == linha and n.tipo in ("estacao", "maquina", "kit")]
        xs = _unicos([0.0] + [v for n in nos for v in (n.x0, n.x1)])
        y_cota = yb - papel(6.5)
        # referência da linha de chamada: borda superior do equipamento mais alto naquele x
        refs = []
        for x in xs:
            cand = [n.y + n.larg / 2 for n in nos if abs(n.x0 - x) < 1 or abs(n.x1 - x) < 1]
            refs.append(max(cand) if cand else y_cota)
        ct.horizontal(xs, y_cota, refs)
        # posição em y dos equipamentos (cadeia vertical à direita do último posto)
        eq = [n for n in nos if n.tipo != "kit"]
        x_cota = max(n.x1 for n in eq) + papel(25)
        ys = _unicos([ya, yb] + [v for n in eq for v in (n.y - n.larg / 2, n.y + n.larg / 2)], tol=50)
        ct.vertical(ys, x_cota, [max((n.x1 for n in eq if abs(n.y - n.larg / 2 - y) < 60 or abs(n.y + n.larg / 2 - y) < 60),
                                     default=x_cota) for y in ys])

    # ---- moldura, título, legenda, tabela e carimbo (mm de folha) --------------------
    af.add_patch(Rectangle((MARGEM_ESQ, MARGEM), FOLHA[0] - MARGEM_ESQ - MARGEM, FOLHA[1] - 2 * MARGEM,
                           fc="none", ec=PRETO, lw=LW_GROSSA * 1.4))
    af.plot([COL_DIR - 4, COL_DIR - 4], [MARGEM, FOLHA[1] - MARGEM], color=PRETO, lw=LW_FINA * 1.5)
    titulo = f"PLANTA BAIXA — LAYOUT {cen.nome.upper()}"
    af.text(MARGEM_ESQ + 8, FOLHA[1] - MARGEM - 8, titulo, fontsize=TXT_TIT * 1.3, weight="bold", va="top")
    af.text(MARGEM_ESQ + 8, FOLHA[1] - MARGEM - 18,
            f"{cen.descricao}  Escala 1:{ESCALA} · cotas em mm.", fontsize=TXT_ROT, va="top", color="#333333")

    xl, yl = COL_DIR + 2, FOLHA[1] - MARGEM - 8
    af.text(xl, yl, "LEGENDA", fontsize=TXT_ROT * 1.1, weight="bold", va="top")
    itens = [
        ("linha", PRETO, LW_MEDIA, "Equipamento / bancada (projeção do modelo 3D)"),
        ("linha", COR_BUFFER, LW_FINA * 2, "Posição de palete (buffer, área de kits)"),
        ("linha", "#d4a800", LW_FINA * 2, "Faixa de corredor / zona de consolidação"),
        ("seta", COR_FLUXO["6N"], 0, "Fluxo linha 6N (kit poço)"),
        ("seta", COR_FLUXO["7C"], 0, "Fluxo linha 7C (kit painéis/SFM)"),
        ("seta", COR_FLUXO["7D"], 0, "Fluxo linha 7D (kit teto/plataforma)"),
        ("op", CINZA, 0, "Posição de trabalho do operador"),
        ("eixo", CINZA, 0, "Eixo de colunas (passo 8000)"),
    ]
    for i, (tipo, cor, lw, txt) in enumerate(itens):
        y = yl - 9 - i * 6.2
        if tipo == "linha":
            af.plot([xl, xl + 10], [y, y], color=cor, lw=max(lw, LW_FINA * 2))
        elif tipo == "seta":
            af.add_patch(FancyArrowPatch((xl, y), (xl + 10, y), arrowstyle="-|>", mutation_scale=8, color=cor, lw=1.2))
        elif tipo == "op":
            af.add_patch(plt.Circle((xl + 5, y), 2.2, fc="none", ec=cor, lw=LW_FINA, ls=(0, (2, 1.5))))
        else:
            af.plot([xl, xl + 10], [y, y], color=cor, lw=LW_FINA, ls=(0, (6, 2, 1, 2)))
        af.text(xl + 13, y, txt, fontsize=TXT_COTA, va="center")

    # tabela de equipamentos
    eqs = equipamentos(cena)
    yt = yl - 9 - len(itens) * 6.2 - 6
    af.text(xl, yt, "QUADRO DE EQUIPAMENTOS E ÁREAS", fontsize=TXT_ROT * 1.1, weight="bold", va="top")
    cols = [(0, "Código"), (17, "Descrição"), (47, "C × L × A (mm)"), (76, "Centro X"), (92, "Centro Y")]
    yt -= 8
    for dx, h in cols:
        af.text(xl + dx, yt, h, fontsize=TXT_COTA, weight="bold", va="top")
    yt -= 4.2
    af.plot([xl, FOLHA[0] - MARGEM - 2], [yt, yt], color=PRETO, lw=LW_FINA)
    for e in eqs:
        yt -= 1.2
        dims = f"{round(e['c'])}×{round(e['l'])}" + (f"×{e['a']}" if e["a"] else "")
        vals = [e["cod"], e["nome"], dims, f"{round(e['x'])}", f"{round(e['y'])}"]
        for (dx, _), v in zip(cols, vals):
            af.text(xl + dx, yt, v, fontsize=TXT_COTA * 0.85, va="top")
        yt -= 4.0
    af.text(xl, yt - 1.5, "Centro em relação ao canto sudoeste do galpão (0, 0).", fontsize=TXT_COTA * 0.9,
            va="top", color=CINZA)

    # notas
    yn = yt - 10
    af.text(xl, yn, "NOTAS", fontsize=TXT_ROT * 1.1, weight="bold", va="top")
    notas = [
        "1. Cotas em milímetros.",
        "2. Desenho gerado pelo script eox_planta_pdf.py a partir do",
        "   modelo B-Rep do eox_cad.py (vista superior com remoção de",
        "   linhas ocultas). Mesma geometria dos arquivos STEP.",
        "3. Dimensões do galpão, corredores, postos e máquinas: parâmetros",
        "   da seção 1 do eox_cad.py. Conferir com a planta real da",
        "   fábrica antes de usar este desenho para obra ou instalação.",
        "4. Nº de posições de buffer e de kits = fila máxima simulada",
        f"   (seed {sim.SEED_PRINCIPAL}) do cenário {cen.id}.",
    ]
    for i, t in enumerate(notas):
        af.text(xl, yn - 7 - i * 4.4, t, fontsize=TXT_COTA, va="top")

    # carimbo
    cw, chh = FOLHA[0] - MARGEM - COL_DIR + 4, 62.0
    cx0, cy0 = COL_DIR - 4, MARGEM
    af.add_patch(Rectangle((cx0, cy0), cw, chh, fc="white", ec=PRETO, lw=LW_GROSSA))
    lin = [cy0 + 46, cy0 + 32, cy0 + 16]
    for y in lin:
        af.plot([cx0, cx0 + cw], [y, y], color=PRETO, lw=LW_FINA)
    af.plot([cx0 + cw * 0.5, cx0 + cw * 0.5], [cy0, cy0 + 16], color=PRETO, lw=LW_FINA)
    af.plot([cx0 + cw * 0.25, cx0 + cw * 0.25], [cy0, cy0 + 16], color=PRETO, lw=LW_FINA)
    af.plot([cx0 + cw * 0.75, cx0 + cw * 0.75], [cy0, cy0 + 16], color=PRETO, lw=LW_FINA)

    def campo(x, y, rot, val, tam=TXT_ROT, peso="normal"):
        af.text(x + 1.5, y - 1.2, rot, fontsize=TXT_COTA * 0.8, color=CINZA, va="top")
        af.text(x + 1.5, y - 5.0, val, fontsize=tam, va="top", weight=peso)

    campo(cx0, cy0 + chh, "PROJETO", "Linha de montagem de elevadores EOX", TXT_ROT, "bold")
    campo(cx0, cy0 + 46, "DESENHO", f"Planta baixa — layout {cen.nome} ({cen.id})", TXT_ROT, "bold")
    campo(cx0, cy0 + 32, "GRUPO", "B. Berrino · M. Wandscheer · M. Heineck · G. Heineck", TXT_COTA * 1.05)
    campo(cx0, cy0 + 16, "ESCALA", f"1:{ESCALA}")
    campo(cx0 + cw * 0.25, cy0 + 16, "UNIDADE", "mm")
    campo(cx0 + cw * 0.5, cy0 + 16, "DATA", dt.date.today().strftime("%d/%m/%Y"))
    campo(cx0 + cw * 0.75, cy0 + 16, "FOLHA", f"{n_folha}/{n_total} · A1")

    # escala gráfica
    xs0, ys0 = MARGEM_ESQ + 10, MARGEM + 8
    for i in range(5):
        af.add_patch(Rectangle((xs0 + i * 10, ys0), 10, 2, fc=PRETO if i % 2 == 0 else "white", ec=PRETO, lw=LW_FINA))
        af.text(xs0 + i * 10, ys0 + 3, f"{i}", fontsize=TXT_COTA * 0.9, ha="center")
    af.text(xs0 + 50, ys0 + 3, "5 m", fontsize=TXT_COTA * 0.9, ha="center")
    af.text(xs0 + 58, ys0 + 1, f"Escala gráfica 1:{ESCALA}", fontsize=TXT_COTA, va="center")
    # norte do projeto
    nx, ny = MARGEM_ESQ + 110, MARGEM + 9
    af.add_patch(Polygon([(nx, ny + 8), (nx - 3, ny - 2), (nx, ny), (nx + 3, ny - 2)], fc=PRETO, ec=PRETO, lw=0.5))
    af.text(nx, ny + 9.5, "N (projeto)", ha="center", fontsize=TXT_COTA)
    return fig


# =============================================================================
# 5. EXECUÇÃO
# =============================================================================
def main() -> None:
    ap = argparse.ArgumentParser(description="Planta 2D cotada (PDF) dos layouts AS-IS e TO-BE")
    ap.add_argument("--saida", default="resultados/planta_2d", help="pasta de saída")
    args = ap.parse_args()
    pasta = Path(args.saida)
    pasta.mkdir(parents=True, exist_ok=True)

    bib = cad.Biblioteca()
    cenarios = {"asis": sim.CENARIOS[0], "tobe": sim.CENARIOS[1]}
    pdf_path = pasta / "eox_planta_2d.pdf"
    with PdfPages(pdf_path, metadata={"Title": "EOX — Planta baixa cotada AS-IS e TO-BE",
                                      "Subject": "Layout da linha de montagem de elevadores EOX",
                                      "Creator": "eox_planta_pdf.py"}) as pdf:
        for i, (chave, cen) in enumerate(cenarios.items(), start=1):
            print(f"[{cen.nome}] montando a cena e projetando a vista superior…")
            cena = cad.montar_cena(cen, bib)
            fig = desenhar_folha(cena, chave, i, len(cenarios))
            pdf.savefig(fig)
            fig.savefig(pasta / f"eox_planta_2d_{chave}.png", dpi=110)
            plt.close(fig)
    print(f"Arquivo gerado: {pdf_path} (+ prévias PNG)")


if __name__ == "__main__":
    main()
