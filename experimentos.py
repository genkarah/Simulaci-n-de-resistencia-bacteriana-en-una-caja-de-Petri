"""Experimentos reproducibles usados en la sección de Resultados del README.

Ejecutar con:  python experimentos.py
Guarda las figuras en docs/img/ y las tablas en docs/datos/ (tarda unos minutos).
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")            # solo se guardan imágenes, no se abren ventanas
import matplotlib.pyplot as plt

import calculo as c

CARPETA_IMG = Path(__file__).parent / "docs" / "img"
CARPETA_DATOS = Path(__file__).parent / "docs" / "datos"
SEMILLAS = range(1, 11)          # 10 repeticiones por experimento


def correr(Ns, Nr, dosis, modo, horas, semilla):
    c.semilla = semilla
    sim = c.nueva_simulacion(Ns, Nr, dosis, modo)
    c.avanzar(sim, c.horas_a_pasos(horas))
    return sim


def aplicar_dosis(sim, dosis, modo):
    # Igual que la opción "Continuar" del menú
    c.agregar_antibiotico(sim, dosis, modo)
    sim["historial"][-1] = c.registro_actual(sim)
    sim["concentraciones"][-1] = sim["concentracion"].copy()


def guardar(fig, nombre):
    fig.savefig(CARPETA_IMG / nombre, dpi=130, bbox_inches="tight", facecolor="#fcfcfb")
    plt.close(fig)
    print(f"  figura: docs/img/{nombre}")


# ---------------------------------------------------------------------------
# E1. Crecimiento sin antibiótico
# ---------------------------------------------------------------------------

def experimento_sin_antibiotico():
    print("E1. Sin antibiótico (900 S + 100 R, 48 h, 10 semillas)")
    filas = []
    for s in SEMILLAS:
        r = correr(900, 100, 0, "uniforme", 48, s)["historial"]
        filas.append({"semilla": s,
                      "tiempo_lleno_h": next(x["tiempo_h"] for x in r if x["vacios"] < 0.05 * c.capacidad_maxima),
                      "pct_R_24h": c.porcentaje_resistentes(r[48]),
                      "pct_R_48h": c.porcentaje_resistentes(r[-1])})
    df = pd.DataFrame(filas)
    df.to_csv(CARPETA_DATOS / "e1_sin_antibiotico.csv", index=False)
    print(df.describe().loc[["mean", "min", "max"]].round(2).to_string())

    sim = correr(900, 100, 0, "uniforme", 48, 1)
    hist = c.historial_a_dataframe(sim)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.8))
    a1.plot(hist["tiempo_h"], hist["sensibles"], color=c.COLOR_SENSIBLE, lw=2, label="Sensibles $N_s$")
    a1.plot(hist["tiempo_h"], hist["resistentes"], color=c.COLOR_RESISTENTE, lw=2, label="Resistentes $N_r$")
    a1.axhline(c.capacidad_maxima, color=c.COLOR_TENUE, ls="--", lw=1)
    a1.set_ylim(0, c.capacidad_maxima * 1.08)
    c._estilo_panel(a1, "Número de bacterias", "Bacterias")
    c._leyenda(a1)
    a2.plot(hist["tiempo_h"], 100 * hist["fraccion_resistentes"], color=c.COLOR_RESISTENTE, lw=2)
    a2.set_ylim(0, 20)
    a2.set_yticks(range(0, 21, 5))
    a2.yaxis.set_major_formatter(lambda v, _: f"{v:.0f}%")
    c._estilo_panel(a2, "Fracción de resistentes", "Resistentes")
    for ax in (a1, a2):
        ax.set_xlabel("Tiempo (h)", color=c.COLOR_TINTA_2, fontsize=9)
        ax.set_facecolor("#fcfcfb")
    fig.tight_layout()
    guardar(fig, "e1_sin_antibiotico.png")
    return df


# ---------------------------------------------------------------------------
# E2. Barrido de dosis (antibiótico uniforme)
# ---------------------------------------------------------------------------

DOSIS = [0, 0.05, 0.1, 0.2, 0.5, 1, 2, 4, 8, 12, 16, 24, 32]


def experimento_barrido_dosis():
    print("E2. Barrido de dosis (900 S + 100 R, 24 h, 10 semillas por dosis)")
    filas = []
    for d in DOSIS:
        for s in SEMILLAS:
            r = correr(900, 100, d, "uniforme", 24, s)["historial"][-1]
            filas.append({"dosis": d, "semilla": s, "sensibles": r["sensibles"],
                          "resistentes": r["resistentes"]})
    df = pd.DataFrame(filas)
    df.to_csv(CARPETA_DATOS / "e2_barrido_dosis.csv", index=False)

    resumen = df.groupby("dosis").agg(
        sensibles=("sensibles", "mean"), resistentes=("resistentes", "mean"),
        R_min=("resistentes", "min"), R_max=("resistentes", "max"),
        cajas_esteriles=("resistentes", lambda x: int(((x == 0) & (df.loc[x.index, "sensibles"] == 0)).sum())))
    resumen["pct_R"] = 100 * resumen["resistentes"] / (resumen["sensibles"] + resumen["resistentes"])
    print(resumen.round(1).to_string())

    crit_s = c.concentracion_critica(c.prob_reproduccion_sensible, c.CMI_SENSIBLE)
    crit_r = c.concentracion_critica(c.prob_reproduccion_resistente, c.CMI_RESISTENTE)
    x = [d if d > 0 else 0.02 for d in resumen.index]        # la dosis 0 se dibuja a la izquierda

    fig, ax = plt.subplots(figsize=(10, 4.6))
    ax.axvspan(crit_s, crit_r, color=c.COLOR_RESISTENTE, alpha=0.08, lw=0)
    ax.text(np.sqrt(crit_s * crit_r), c.capacidad_maxima * 1.02, "ventana de selección",
            ha="center", fontsize=9, color=c.COLOR_TINTA_2)
    ax.plot(x, resumen["sensibles"], "o-", color=c.COLOR_SENSIBLE, lw=2, ms=6, label="Sensibles (final)")
    ax.plot(x, resumen["resistentes"], "o-", color=c.COLOR_RESISTENTE, lw=2, ms=6, label="Resistentes (final)")
    ax.fill_between(x, resumen["R_min"], resumen["R_max"], color=c.COLOR_RESISTENTE, alpha=0.15, lw=0)
    for valor, color, nombre in ((crit_s, c.COLOR_SENSIBLE, "crítica S"), (crit_r, c.COLOR_RESISTENTE, "crítica R")):
        ax.axvline(valor, color=color, ls="--", lw=1.2)
        ax.text(valor, -170, f"{nombre}\n{valor:.3g}", ha="center", va="top", fontsize=8, color=c.COLOR_TINTA_2)
    ax.set_xscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(["0"] + [f"{d:g}" for d in resumen.index[1:]], fontsize=8)
    ax.set_ylim(0, c.capacidad_maxima * 1.1)
    ax.set_xlabel("Dosis inicial de eritromicina (µg/mL, escala log)", color=c.COLOR_TINTA_2, fontsize=9,
                  labelpad=26)
    c._estilo_panel(ax, "Población final a las 24 h según la dosis (media de 10 corridas)", "Bacterias")
    c._leyenda(ax)
    ax.set_facecolor("#fcfcfb")
    fig.tight_layout()
    guardar(fig, "e2_barrido_dosis.png")
    return resumen


# ---------------------------------------------------------------------------
# E3. Disco de antibiótico (halo de inhibición)
# ---------------------------------------------------------------------------

def experimento_disco():
    print("E3. Disco de 20 µg/mL aplicado a las 6 h (900 S + 100 R, 24 h en total)")
    c.semilla = 42
    sim = c.nueva_simulacion(900, 100, 0, "uniforme")
    c.avanzar(sim, 12)
    aplicar_dosis(sim, 20, "disco")
    c.avanzar(sim, 36)
    r = sim["historial"][-1]
    print(f"  final: S = {r['sensibles']}, R = {r['resistentes']}, vacíos = {r['vacios']}")
    guardar(c.mosaico_caja(sim), "e3_disco_mosaico.png")
    return sim


# ---------------------------------------------------------------------------
# E4. Origen de la resistencia (mutación + selección)
# ---------------------------------------------------------------------------

def experimento_origen():
    print("E4. Solo sensibles: 24 h sin antibiótico y luego 0.4 µg/mL por 24 h (10 semillas)")
    filas, ejemplo = [], None
    for s in SEMILLAS:
        c.semilla = s
        sim = c.nueva_simulacion(1000, 0, 0, "uniforme")
        c.avanzar(sim, 48)
        antes = sim["historial"][-1]
        aplicar_dosis(sim, 0.4, "uniforme")
        c.avanzar(sim, 48)
        fin = sim["historial"][-1]
        filas.append({"semilla": s, "mutaciones": fin["mutaciones_acum"],
                      "transferencias": fin["transferencias_acum"],
                      "R_antes_antibiotico": antes["resistentes"],
                      "S_final": fin["sensibles"], "R_final": fin["resistentes"]})
        if ejemplo is None and antes["resistentes"] > 0 and fin["resistentes"] > 0:
            ejemplo = sim
    df = pd.DataFrame(filas)
    df.to_csv(CARPETA_DATOS / "e4_origen_resistencia.csv", index=False)
    print(df.to_string(index=False))
    if ejemplo is not None:
        guardar(c.graficar(ejemplo), "e4_origen_resistencia.png")
    return df


if __name__ == "__main__":
    CARPETA_IMG.mkdir(parents=True, exist_ok=True)
    CARPETA_DATOS.mkdir(parents=True, exist_ok=True)
    semilla_original = c.semilla
    experimento_sin_antibiotico()
    experimento_barrido_dosis()
    experimento_disco()
    experimento_origen()
    c.semilla = semilla_original
