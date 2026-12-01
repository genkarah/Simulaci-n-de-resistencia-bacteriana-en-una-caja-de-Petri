from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.animation import FuncAnimation, PillowWriter, FFMpegWriter


# Estados
VACIO = 0
SENSIBLE = 1
RESISTENTE = 2


# Paramertos de la caja de Petri

filas = 50
columnas = 50

poblacion_sensible = 900
poblacion_resistente = 100

semilla = 42

capacidad_maxima = filas * columnas


# Parámetros del tiempo

horas_iniciales = 24       # tiempo a simular por corrida
minutos_por_paso = 30      # cada paso representa 30 minutos (tiempo de duplicación de S. pyogenes en buen medio)


# Par de reproducción (probabilidad por paso de tiempo)

prob_reproduccion_sensible = 0.30
costo_fitness = 0.15       # las resistentes se reproducen un 15 % más lento
prob_reproduccion_resistente = prob_reproduccion_sensible * (1 - costo_fitness)

prob_muerte_natural = 0.02  # muerte basal por paso, aun sin antibiótico


# Parámetros de adquisición de resistencia (sensible -> resistente)
# Valores aumentados respecto a la realidad para que los eventos se vean en una caja de 2500 celdas.

prob_mutacion = 1e-3         # por división de una sensible: la hija nace resistente (mutación en el ribosoma)
prob_transferencia = 5e-4    # por paso y por cada vecina resistente: la sensible recibe el gen erm(B)/mef(A) (conjugación, transposón Tn916)


# Parámetros del antibiótico (eritromicina), concentraciones en µg/mL

dosis_inicial = 1.0          # concentración aplicada al inicio
modo_inicial = "uniforme"    # "uniforme" (en todo el agar) o "disco" (sale del centro)

CMI_SENSIBLE = 0.12          # concentración mínima inhibitoria de las sensibles
CMI_RESISTENTE = 8.0         # CMI de las resistentes (fenotipo tipo mef(A))
COEF_HILL = 2                # qué tan abrupta es la respuesta alrededor de la CMI

prob_muerte_max_antibiotico = 0.35  # muerte extra por paso con efecto máximo
                                    # (la eritromicina es sobre todo bacteriostática)

vida_media_antibiotico_h = 10.0     # el antibiótico se degrada con el tiempo
radio_disco = 12                    # dispersión (en celdas) del modo "disco"


# Vecindad de Moore: las 8 celdas alrededor de una bacteria
VECINDAD_MOORE = [
    (-1, -1), (-1, 0), (-1, 1),
    ( 0, -1),          ( 0, 1),
    ( 1, -1), ( 1, 0), ( 1, 1),
]


def crear_caja_petri(filas, columnas, Ns, Nr, semilla=None):

    capacidad = filas * columnas

    # Validar dimensiones
    if filas <= 0 or columnas <= 0:
        raise ValueError("Las dimensiones deben ser positivas.")

    # Validar poblaciones
    if not isinstance(Ns, (int, np.integer)) or not isinstance(Nr, (int, np.integer)):
        raise ValueError("Las poblaciones deben ser números enteros.")

    if Ns < 0 or Nr < 0:
        raise ValueError("Las poblaciones no pueden ser negativas.")

    if Ns + Nr > capacidad:
        raise ValueError("La población supera la capacidad de la matriz.")

    # Crear generador aleatorio
    rng = np.random.default_rng(semilla)

    # Crear una matriz vacía
    caja = np.zeros((filas, columnas), dtype=np.uint8)

    # Seleccionar posiciones únicas aleatoriamente
    posiciones = rng.choice(
        capacidad,
        size=Ns + Nr,
        replace=False
    )

    # Convertir la matriz en una vista unidimensional
    caja_plana = caja.ravel()

    # Colocar bacterias sensibles
    caja_plana[posiciones[:Ns]] = SENSIBLE

    # Colocar bacterias resistentes
    caja_plana[posiciones[Ns:]] = RESISTENTE

    return caja


# ---------------------------------------------------------------------------
# Antibiótico
# ---------------------------------------------------------------------------

def perfil_antibiotico(filas, columnas, dosis, modo):
    # Devuelve la matriz de concentración que aporta una dosis
    if modo == "uniforme":
        return np.full((filas, columnas), dosis, dtype=float)

    if modo == "disco":
        # Disco de papel en el centro: concentración máxima en el centro que disminuye con la distancia (perfil gaussiano)
        i, j = np.indices((filas, columnas))
        ci, cj = (filas - 1) / 2, (columnas - 1) / 2
        distancia2 = (i - ci) ** 2 + (j - cj) ** 2
        return dosis * np.exp(-distancia2 / (2 * radio_disco ** 2))

    raise ValueError("El modo debe ser 'uniforme' o 'disco'.")


def efecto_antibiotico(concentracion, cmi):
    # Curva de Hill: 0 = sin efecto, 0.5 justo en la CMI, -> 1 muy por encima
    c = concentracion ** COEF_HILL
    return c / (c + cmi ** COEF_HILL)


def concentracion_critica(prob_reproduccion, cmi):
    # Concentración a la que nacimientos = muertes (con espacio libre): prob_reproduccion * (1 - e) = muerte_natural + (1 - muerte_natural) * muerte_max * e
    # Por encima de este valor la población decrece; por debajo puede crecer.
    muerte_max = (1 - prob_muerte_natural) * prob_muerte_max_antibiotico
    e = (prob_reproduccion - prob_muerte_natural) / (prob_reproduccion + muerte_max)
    if e <= 0:
        return 0.0   # ni siquiera sin antibiótico alcanza a reponerse
    # Se despeja C de la curva de Hill: e = C^h / (C^h + CMI^h)
    return cmi * (e / (1 - e)) ** (1 / COEF_HILL)


def horas_sobre_umbral(concentracion, umbral):
    # Cuánto tiempo más seguirá la concentración por encima del umbral (por degradación)
    if umbral <= 0 or concentracion <= umbral:
        return 0.0
    return vida_media_antibiotico_h * np.log2(concentracion / umbral)


def degradar_antibiotico(concentracion):
    # Decaimiento exponencial según la vida media
    factor = 0.5 ** ((minutos_por_paso / 60) / vida_media_antibiotico_h)
    return concentracion * factor


# ---------------------------------------------------------------------------
# Dinámica
# ---------------------------------------------------------------------------

def vecinos_vacios(caja, i, j):

    filas, columnas = caja.shape
    vacios = []
    for di, dj in VECINDAD_MOORE:
        ni, nj = i + di, j + dj
        if 0 <= ni < filas and 0 <= nj < columnas and caja[ni, nj] == VACIO:
            vacios.append((ni, nj))
    return vacios


def contar_vecinos(mascara):
    # Para cada celda, cuántas de sus 8 vecinas cumplen la máscara (bordes sin vecinos)
    relleno = np.pad(mascara.astype(int), 1)
    filas, columnas = mascara.shape
    total = np.zeros((filas, columnas), dtype=int)
    for di, dj in VECINDAD_MOORE:
        total += relleno[1 + di:1 + di + filas, 1 + dj:1 + dj + columnas]
    return total


def paso_de_tiempo(caja, concentracion, rng):

    # Efecto del antibiótico en cada celda según el tipo de bacteria
    efecto = np.zeros(caja.shape)
    efecto[caja == SENSIBLE] = efecto_antibiotico(concentracion[caja == SENSIBLE], CMI_SENSIBLE)
    efecto[caja == RESISTENTE] = efecto_antibiotico(concentracion[caja == RESISTENTE], CMI_RESISTENTE)

    # 1) Muerte: natural + causada por el antibiótico
    p_muerte = prob_muerte_natural + (1 - prob_muerte_natural) * prob_muerte_max_antibiotico * efecto
    mueren = (caja != VACIO) & (rng.random(caja.shape) < p_muerte)

    nueva = caja.copy()
    nueva[mueren] = VACIO

    # 2) Reproducción: el antibiótico frena la división (efecto bacteriostático)
    prob_base = {SENSIBLE: prob_reproduccion_sensible, RESISTENTE: prob_reproduccion_resistente}

    ocupadas = np.argwhere(nueva != VACIO)
    rng.shuffle(ocupadas)

    mutaciones = 0
    for i, j in ocupadas:
        tipo = nueva[i, j]
        p = prob_base[tipo] * (1 - efecto[i, j])
        if rng.random() < p:
            # Se revisa "nueva" para que dos bacterias no ocupen la misma celda
            vacios = vecinos_vacios(nueva, i, j)
            if vacios:
                ni, nj = vacios[rng.integers(len(vacios))]
                hija = tipo
                # 3) Mutación: al copiar su ADN, una sensible puede tener una hija resistente
                if tipo == SENSIBLE and rng.random() < prob_mutacion:
                    hija = RESISTENTE
                    mutaciones += 1
                nueva[ni, nj] = hija

    # 4) Transferencia horizontal: una sensible en contacto con resistentes puede
    #    recibir el gen de resistencia; con k vecinas resistentes: 1 - (1 - p)^k
    k = contar_vecinos(nueva == RESISTENTE)
    p_transferencia = 1 - (1 - prob_transferencia) ** k
    reciben = (nueva == SENSIBLE) & (rng.random(caja.shape) < p_transferencia)
    nueva[reciben] = RESISTENTE

    eventos = {"mutaciones": mutaciones, "transferencias": int(reciben.sum())}
    return nueva, eventos


def contar(caja):
    return {
        "sensibles": int(np.sum(caja == SENSIBLE)),
        "resistentes": int(np.sum(caja == RESISTENTE)),
        "vacios": int(np.sum(caja == VACIO)),
    }


def registro_actual(sim):
    return {
        "paso": sim["paso"],
        "tiempo_h": sim["paso"] * minutos_por_paso / 60,
        **contar(sim["caja"]),
        "conc_media": float(sim["concentracion"].mean()),
        "conc_max": float(sim["concentracion"].max()),
        "mutaciones_acum": sim["mutaciones"],          # eventos acumulados desde t = 0
        "transferencias_acum": sim["transferencias"],
    }


# ---------------------------------------------------------------------------
# Manejo de la simulación (se puede reiniciar o continuar)
# ---------------------------------------------------------------------------

def nueva_simulacion(Ns, Nr, dosis, modo):
    # Un solo generador para toda la simulación (reproducible con la semilla)
    rng = np.random.default_rng(semilla)
    caja = crear_caja_petri(filas, columnas, Ns, Nr, semilla=rng)

    sim = {
        "caja": caja,
        "concentracion": np.zeros((filas, columnas)),
        "paso": 0,
        "rng": rng,
        "estados": [caja.copy()],          # matriz en cada paso (para animar después)
        "concentraciones": [],              # concentración en cada paso
        "historial": [],                    # conteos en cada paso
        "dosis_aplicadas": [],              # (paso, dosis, modo)
        "mutaciones": 0,                    # sensibles -> resistentes por mutación
        "transferencias": 0,                # sensibles -> resistentes por transferencia
    }
    agregar_antibiotico(sim, dosis, modo)
    sim["concentraciones"].append(sim["concentracion"].copy())
    sim["historial"].append(registro_actual(sim))
    return sim


def agregar_antibiotico(sim, dosis, modo):
    if dosis <= 0:
        return
    sim["concentracion"] = sim["concentracion"] + perfil_antibiotico(filas, columnas, dosis, modo)
    sim["dosis_aplicadas"].append((sim["paso"], dosis, modo))


def avanzar(sim, pasos):
    for _ in range(pasos):
        sim["caja"], eventos = paso_de_tiempo(sim["caja"], sim["concentracion"], sim["rng"])
        sim["mutaciones"] += eventos["mutaciones"]
        sim["transferencias"] += eventos["transferencias"]
        sim["concentracion"] = degradar_antibiotico(sim["concentracion"])
        sim["paso"] += 1

        sim["estados"].append(sim["caja"].copy())
        sim["concentraciones"].append(sim["concentracion"].copy())
        sim["historial"].append(registro_actual(sim))


# ---------------------------------------------------------------------------
# Resultados
# ---------------------------------------------------------------------------

def porcentaje_resistentes(registro):
    poblacion = registro["sensibles"] + registro["resistentes"]
    if poblacion == 0:
        return 0.0
    return 100 * registro["resistentes"] / poblacion


def mostrar_tabla(historial, max_filas=16):
    # Si hay muchos pasos, solo se muestran algunos (siempre el último)
    salto = max(1, int(np.ceil(len(historial) / max_filas)))
    filas_mostrar = historial[::salto]
    if filas_mostrar[-1] is not historial[-1]:
        filas_mostrar.append(historial[-1])

    print(f"{'Paso':>4} {'Tiempo (h)':>10} {'Sensibles':>10} {'Resistentes':>12} "
          f"{'Vacíos':>7} {'% Resist.':>9} {'Antib. (µg/mL)':>15} {'Mut.':>5} {'Transf.':>7}")
    for r in filas_mostrar:
        print(f"{r['paso']:>4} {r['tiempo_h']:>10.1f} {r['sensibles']:>10} {r['resistentes']:>12} "
              f"{r['vacios']:>7} {porcentaje_resistentes(r):>8.1f}% {r['conc_media']:>15.3f} "
              f"{r['mutaciones_acum']:>5} {r['transferencias_acum']:>7}")


def mostrar_umbrales(concentracion):
    c_min, c_max = float(concentracion.min()), float(concentracion.max())
    print("-" * 60)
    print(f" Concentración actual en la caja: {c_min:.3f} a {c_max:.3f} µg/mL")
    print(" Concentración crítica (arriba de ella la población decrece):")

    tipos = [
        ("Sensibles", prob_reproduccion_sensible, CMI_SENSIBLE),
        ("Resistentes", prob_reproduccion_resistente, CMI_RESISTENTE),
    ]
    for nombre, prob, cmi in tipos:
        critica = concentracion_critica(prob, cmi)
        if c_min > critica:
            estado = f"letal en toda la caja (~{horas_sobre_umbral(c_min, critica):.1f} h más)"
        elif c_max > critica:
            estado = f"letal solo en parte de la caja (~{horas_sobre_umbral(c_max, critica):.1f} h más)"
        else:
            estado = "por debajo: pueden crecer"
        print(f"   {nombre:<12} {critica:>7.3f} µg/mL -> {estado}")
    print("-" * 60)


def mostrar_resultados(sim, desde_paso):
    tramo = sim["historial"][desde_paso:]
    inicio, fin = tramo[0], tramo[-1]

    print()
    mostrar_tabla(tramo)

    print()
    print("=" * 60)
    print(f" Resultados a las {fin['tiempo_h']:.1f} h (paso {fin['paso']})")
    print("=" * 60)
    print(f" Sensibles:    {inicio['sensibles']:>5} -> {fin['sensibles']:>5}")
    print(f" Resistentes:  {inicio['resistentes']:>5} -> {fin['resistentes']:>5}")
    print(f" Vacíos:       {inicio['vacios']:>5} -> {fin['vacios']:>5}")
    print(f" % resistentes: {porcentaje_resistentes(inicio):.1f}% -> {porcentaje_resistentes(fin):.1f}%")
    print(f" Antibiótico (media): {inicio['conc_media']:.3f} -> {fin['conc_media']:.3f} µg/mL")
    if sim["dosis_aplicadas"]:
        dosis = ", ".join(f"{d} µg/mL {m} en t={p * minutos_por_paso / 60:.1f} h"
                          for p, d, m in sim["dosis_aplicadas"])
        print(f" Dosis aplicadas: {dosis}")
    else:
        print(" Dosis aplicadas: ninguna")
    print(f" Nuevas resistentes por mutación:      {fin['mutaciones_acum'] - inicio['mutaciones_acum']:>5}")
    print(f" Nuevas resistentes por transferencia: {fin['transferencias_acum'] - inicio['transferencias_acum']:>5}")

    mostrar_umbrales(sim["concentracion"])

    # Lectura rápida del resultado
    if fin["sensibles"] == 0 and fin["resistentes"] == 0:
        print(" -> La caja quedó estéril: ambas poblaciones se extinguieron.")
    elif fin["sensibles"] == 0:
        print(" -> Las sensibles se extinguieron: solo sobreviven resistentes.")
    elif fin["resistentes"] == 0 and inicio["resistentes"] == 0:
        print(" -> No hay resistentes (ninguna mutación o transferencia sobrevivió).")
    elif fin["resistentes"] == 0:
        print(" -> Las resistentes se extinguieron.")
    elif porcentaje_resistentes(fin) > 50:
        print(" -> Las resistentes ahora son mayoría (selección por antibiótico).")
    elif porcentaje_resistentes(fin) - porcentaje_resistentes(inicio) > 1:
        print(" -> La fracción de resistentes aumentó.")
    elif porcentaje_resistentes(inicio) - porcentaje_resistentes(fin) > 1:
        print(" -> La fracción de resistentes disminuyó.")
    else:
        print(" -> La fracción de resistentes se mantuvo casi igual.")
    print("=" * 60)


# ---------------------------------------------------------------------------
# Registro (pandas) y gráficas
# ---------------------------------------------------------------------------

CARPETA_RESULTADOS = Path(__file__).parent / "resultados"

# Colores: azul = sensibles, naranja = resistentes (paleta validada para daltonismo)
COLOR_SENSIBLE = "#2a78d6"
COLOR_RESISTENTE = "#eb6834"
COLOR_TINTA = "#0b0b0b"
COLOR_TINTA_2 = "#52514e"
COLOR_TENUE = "#898781"
COLOR_REJILLA = "#e1e0d9"
COLOR_EJE = "#c3c2b7"


def historial_a_dataframe(sim):
    # Convierte el historial (lista de diccionarios) en una tabla de pandas
    df = pd.DataFrame(sim["historial"])

    df["poblacion_total"] = df["sensibles"] + df["resistentes"]
    # Si no queda ninguna bacteria la fracción no está definida (queda vacía/NaN)
    df["fraccion_resistentes"] = df["resistentes"] / df["poblacion_total"].where(df["poblacion_total"] > 0)

    # Dosis aplicada en cada paso (0 si no se aplicó nada)
    df["dosis_aplicada"] = 0.0
    for paso, dosis, _ in sim["dosis_aplicadas"]:
        df.loc[df["paso"] == paso, "dosis_aplicada"] += dosis

    return df.set_index("paso")


def guardar_resultados(sim, carpeta=CARPETA_RESULTADOS):
    # Guarda la tabla (CSV) y las gráficas (PNG) con la fecha y hora en el nombre
    carpeta.mkdir(exist_ok=True)
    marca = datetime.now().strftime("%Y%m%d_%H%M%S")

    ruta_csv = carpeta / f"simulacion_{marca}.csv"
    historial_a_dataframe(sim).to_csv(ruta_csv, encoding="utf-8-sig")  # utf-8-sig: Excel lee bien los acentos

    ruta_png = carpeta / f"graficas_{marca}.png"
    fig = graficar(sim)
    fig.savefig(ruta_png, dpi=150, bbox_inches="tight")
    plt.close(fig)

    return ruta_csv, ruta_png


def _estilo_panel(ax, titulo, etiqueta_y):
    # Rejilla y ejes discretos para que destaquen los datos
    ax.set_title(titulo, loc="left", fontsize=11, color=COLOR_TINTA, pad=8)
    ax.set_ylabel(etiqueta_y, color=COLOR_TINTA_2, fontsize=9)
    ax.grid(True, axis="y", color=COLOR_REJILLA, linewidth=0.8)
    ax.set_axisbelow(True)
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)
    for lado in ("left", "bottom"):
        ax.spines[lado].set_color(COLOR_EJE)
    ax.tick_params(colors=COLOR_TENUE, labelsize=8)


def _leyenda(ax):
    # Leyenda en la línea del título (a la derecha), para no tapar los datos
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1), frameon=False, fontsize=8.5,
              ncol=2, labelcolor=COLOR_TINTA_2, borderaxespad=0.3)


def _marcar_dosis(ax, df):
    # Línea vertical punteada en cada momento en que se aplicó antibiótico
    for t in df.loc[df["dosis_aplicada"] > 0, "tiempo_h"]:
        ax.axvline(t, color=COLOR_TENUE, linestyle=":", linewidth=1)


def graficar(sim):
    df = historial_a_dataframe(sim)
    t = df["tiempo_h"]
    t_fin = t.iloc[-1]

    fig, ejes = plt.subplots(4, 1, figsize=(9, 11), sharex=True,
                             gridspec_kw={"height_ratios": [3, 2, 2, 1.5]})
    fig.patch.set_facecolor("#fcfcfb")
    ax_pob, ax_frac, ax_conc, ax_ev = ejes

    # 1) Poblaciones N_s(t) y N_r(t)
    ax_pob.plot(t, df["sensibles"], color=COLOR_SENSIBLE, linewidth=2, label="Sensibles $N_s(t)$")
    ax_pob.plot(t, df["resistentes"], color=COLOR_RESISTENTE, linewidth=2, label="Resistentes $N_r(t)$")
    ax_pob.axhline(capacidad_maxima, color=COLOR_TENUE, linestyle="--", linewidth=1)
    ax_pob.text(t_fin, capacidad_maxima, f"capacidad máxima ({capacidad_maxima})", ha="right",
                va="bottom", fontsize=8, color=COLOR_TENUE)
    # Etiquetas directas al final de cada curva
    for col, color in (("sensibles", COLOR_SENSIBLE), ("resistentes", COLOR_RESISTENTE)):
        ax_pob.annotate(f"{df[col].iloc[-1]}", (t_fin, df[col].iloc[-1]), xytext=(4, 0),
                        textcoords="offset points", va="center", fontsize=8, color=COLOR_TINTA_2)
    ax_pob.set_ylim(0, capacidad_maxima * 1.08)
    _leyenda(ax_pob)
    _estilo_panel(ax_pob, "Número de bacterias en el tiempo", "Bacterias")
    _marcar_dosis(ax_pob, df)

    # 2) Fracción de resistentes
    ax_frac.plot(t, 100 * df["fraccion_resistentes"], color=COLOR_RESISTENTE, linewidth=2)
    ax_frac.set_ylim(0, 105)
    ax_frac.yaxis.set_major_formatter(lambda v, _: f"{v:.0f}%")
    _estilo_panel(ax_frac, "Fracción de resistentes  $N_r / (N_s + N_r)$", "Resistentes")
    _marcar_dosis(ax_frac, df)

    # 3) Antibiótico y concentraciones críticas (escala logarítmica: los umbrales difieren ~60 veces)
    crit_s = concentracion_critica(prob_reproduccion_sensible, CMI_SENSIBLE)
    crit_r = concentracion_critica(prob_reproduccion_resistente, CMI_RESISTENTE)
    if df["conc_max"].max() > 0:
        ax_conc.plot(t, df["conc_max"].where(df["conc_max"] > 0), color=COLOR_TINTA, linewidth=2,
                     label="Máxima en la caja")
        ax_conc.plot(t, df["conc_media"].where(df["conc_media"] > 0), color=COLOR_TINTA_2,
                     linewidth=1.5, linestyle="--", label="Media")
        ax_conc.set_yscale("log")
        piso = min(crit_s, df.loc[df["conc_media"] > 0, "conc_media"].min()) / 2
        ax_conc.set_ylim(piso, max(crit_r, df["conc_max"].max()) * 2)
        _leyenda(ax_conc)
    else:
        ax_conc.set_yscale("log")
        ax_conc.set_ylim(crit_s / 2, crit_r * 2)
        ax_conc.text(0.5, 0.5, "Sin antibiótico", transform=ax_conc.transAxes,
                     ha="center", va="center", fontsize=10, color=COLOR_TENUE)
    for valor, color, nombre in ((crit_s, COLOR_SENSIBLE, "sensibles"), (crit_r, COLOR_RESISTENTE, "resistentes")):
        ax_conc.axhline(valor, color=color, linestyle=(0, (5, 3)), linewidth=1.2)
        ax_conc.text(t_fin, valor, f" crítica {nombre}\n {valor:.3g} µg/mL", va="center",
                     fontsize=7.5, color=COLOR_TINTA_2)
    ax_conc.yaxis.set_major_formatter(lambda v, _: f"{v:g}")
    _estilo_panel(ax_conc, "Eritromicina en el agar", "µg/mL (log)")
    _marcar_dosis(ax_conc, df)

    # 4) Eventos acumulados de adquisición de resistencia
    ax_ev.step(t, df["mutaciones_acum"], where="post", color=COLOR_TINTA, linewidth=2, label="Mutación")
    ax_ev.step(t, df["transferencias_acum"], where="post", color=COLOR_TENUE, linewidth=2,
               linestyle="--", label="Transferencia")
    ax_ev.set_ylim(0, max(1, df["mutaciones_acum"].max(), df["transferencias_acum"].max()) * 1.15)
    ax_ev.yaxis.set_major_locator(MaxNLocator(integer=True))
    _leyenda(ax_ev)
    _estilo_panel(ax_ev, "Nuevas resistentes acumuladas", "Eventos")
    _marcar_dosis(ax_ev, df)
    ax_ev.set_xlabel("Tiempo (h)   ·   líneas punteadas verticales = dosis de antibiótico",
                     color=COLOR_TINTA_2, fontsize=9)
    ax_ev.set_xlim(0, t_fin * 1.12 if t_fin > 0 else 1)  # espacio para etiquetas a la derecha

    for ax in ejes:
        ax.set_facecolor("#fcfcfb")

    fig.suptitle(f"Simulación de resistencia a eritromicina · {t_fin:.1f} h",
                 x=0.02, ha="left", fontsize=13, color=COLOR_TINTA)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Visualización de la caja de Petri (imagen, mosaico y video)
# ---------------------------------------------------------------------------

COLOR_AGAR = "#ece6d6"   # espacio vacío: color del agar

# Cada estado de la celda (0, 1, 2) se pinta con un color fijo
MAPA_COLORES = ListedColormap([COLOR_AGAR, COLOR_SENSIBLE, COLOR_RESISTENTE])
NORMA_COLORES = BoundaryNorm([-0.5, 0.5, 1.5, 2.5], MAPA_COLORES.N)

LEYENDA_CAJA = [
    Patch(facecolor=COLOR_AGAR, edgecolor=COLOR_EJE, label="Vacío (agar)"),
    Patch(facecolor=COLOR_SENSIBLE, label="Sensible"),
    Patch(facecolor=COLOR_RESISTENTE, label="Resistente"),
]



def leyenda_caja(sim):
    # Si en algún momento hubo antibiótico no uniforme (disco), se explican los contornos
    elementos = list(LEYENDA_CAJA)
    if any(c.max() - c.min() > 1e-9 for c in sim["concentraciones"]):
        elementos += [
            Line2D([], [], color=COLOR_SENSIBLE, linestyle="--", label="Límite letal sensibles"),
            Line2D([], [], color=COLOR_RESISTENTE, linestyle="--", label="Límite letal resistentes"),
        ]
    return elementos


MAX_CUADROS_VIDEO = 120   # si hay más pasos, se toman cuadros espaciados
CUADROS_POR_SEGUNDO = 8


def dibujar_caja(ax, caja):
    # Dibuja la matriz con 3 colores y devuelve la imagen (para actualizarla en el video)
    imagen = ax.imshow(caja, cmap=MAPA_COLORES, norm=NORMA_COLORES, interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    for lado in ax.spines.values():
        lado.set_color(COLOR_EJE)
    return imagen


def dibujar_umbrales(ax, concentracion):
    # Si el antibiótico NO es uniforme (modo disco), dibuja el contorno donde la
    # concentración es igual a la crítica de cada tipo: dentro de ese contorno es letal
    if concentracion.max() - concentracion.min() < 1e-9:
        return []
    contornos = []
    for prob, cmi, color in ((prob_reproduccion_sensible, CMI_SENSIBLE, COLOR_SENSIBLE),
                             (prob_reproduccion_resistente, CMI_RESISTENTE, COLOR_RESISTENTE)):
        critica = concentracion_critica(prob, cmi)
        if concentracion.min() < critica < concentracion.max():
            contornos.append(ax.contour(concentracion, levels=[critica], colors=[color],
                                        linewidths=1.5, linestyles="--"))
    return contornos


def texto_instante(sim, indice):
    r = sim["historial"][indice]
    return (f"t = {r['tiempo_h']:.1f} h   ·   S = {r['sensibles']}   R = {r['resistentes']}   "
            f"·   antibiótico = {r['conc_media']:.2f} µg/mL")


def mostrar_caja(sim):
    # Imagen del estado actual de la caja
    fig, ax = plt.subplots(figsize=(6.5, 7))
    fig.patch.set_facecolor("#fcfcfb")
    dibujar_caja(ax, sim["caja"])
    dibujar_umbrales(ax, sim["concentracion"])
    ax.set_title(texto_instante(sim, -1), fontsize=9, color=COLOR_TINTA_2)
    ax.legend(handles=leyenda_caja(sim), loc="upper center", bbox_to_anchor=(0.5, -0.02),
              ncol=3, frameon=False, fontsize=9)
    fig.suptitle("Caja de Petri: estado actual", fontsize=13, color=COLOR_TINTA)
    fig.tight_layout()
    return fig


def mosaico_caja(sim, n_instantes=6):
    # Varios instantes de la caja en una sola imagen (útil para el reporte impreso)
    total = len(sim["estados"])
    indices = sorted(set(np.linspace(0, total - 1, n_instantes).round().astype(int)))

    columnas_m = 3
    filas_m = int(np.ceil(len(indices) / columnas_m))
    fig, ejes = plt.subplots(filas_m, columnas_m, figsize=(11, 4.2 * filas_m + 0.8),
                             layout="constrained")
    fig.patch.set_facecolor("#fcfcfb")
    ejes = np.atleast_1d(ejes).ravel()

    for ax, k in zip(ejes, indices):
        r = sim["historial"][k]
        dibujar_caja(ax, sim["estados"][k])
        dibujar_umbrales(ax, sim["concentraciones"][k])
        ax.set_title(f"t = {r['tiempo_h']:.1f} h\nS = {r['sensibles']}  ·  R = {r['resistentes']}",
                     fontsize=9.5, color=COLOR_TINTA_2)
    for ax in ejes[len(indices):]:
        ax.set_visible(False)

    fig.legend(handles=leyenda_caja(sim), loc="outside lower center", ncol=5, frameon=False, fontsize=10)
    fig.suptitle("Evolución de la caja de Petri", fontsize=14, color=COLOR_TINTA)
    return fig


def animacion_caja(sim):
    # Video: la caja a la izquierda y las curvas N_s(t), N_r(t) a la derecha
    df = historial_a_dataframe(sim)
    total = len(sim["estados"])
    salto = max(1, int(np.ceil(total / MAX_CUADROS_VIDEO)))
    cuadros = list(range(0, total, salto))
    if cuadros[-1] != total - 1:
        cuadros.append(total - 1)

    fig, (ax_caja, ax_curvas) = plt.subplots(1, 2, figsize=(11, 5.2),
                                             gridspec_kw={"width_ratios": [1, 1.15]})
    fig.patch.set_facecolor("#fcfcfb")

    imagen = dibujar_caja(ax_caja, sim["estados"][0])
    ax_caja.legend(handles=leyenda_caja(sim), loc="upper center", bbox_to_anchor=(0.5, -0.02),
                   ncol=3, frameon=False, fontsize=8)

    # Curvas completas en tono tenue y la parte ya "recorrida" en color
    t = df["tiempo_h"]
    ax_curvas.plot(t, df["sensibles"], color=COLOR_SENSIBLE, alpha=0.15, linewidth=2)
    ax_curvas.plot(t, df["resistentes"], color=COLOR_RESISTENTE, alpha=0.15, linewidth=2)
    linea_s, = ax_curvas.plot([], [], color=COLOR_SENSIBLE, linewidth=2, label="Sensibles $N_s(t)$")
    linea_r, = ax_curvas.plot([], [], color=COLOR_RESISTENTE, linewidth=2, label="Resistentes $N_r(t)$")
    marcador = ax_curvas.axvline(0, color=COLOR_TENUE, linewidth=1)
    ax_curvas.set_xlim(0, max(t.iloc[-1], 0.5))
    ax_curvas.set_ylim(0, capacidad_maxima * 1.05)
    ax_curvas.set_xlabel("Tiempo (h)", color=COLOR_TINTA_2, fontsize=9)
    _estilo_panel(ax_curvas, "Número de bacterias", "Bacterias")
    _leyenda(ax_curvas)
    _marcar_dosis(ax_curvas, df)
    ax_curvas.set_facecolor("#fcfcfb")

    titulo = fig.suptitle("", fontsize=11, color=COLOR_TINTA)
    contornos = []

    def actualizar(k):
        imagen.set_data(sim["estados"][k])
        for c in contornos:
            c.remove()
        contornos[:] = dibujar_umbrales(ax_caja, sim["concentraciones"][k])
        linea_s.set_data(t.iloc[:k + 1], df["sensibles"].iloc[:k + 1])
        linea_r.set_data(t.iloc[:k + 1], df["resistentes"].iloc[:k + 1])
        marcador.set_xdata([t.iloc[k]])
        titulo.set_text(texto_instante(sim, k))
        return [imagen, linea_s, linea_r, marcador, titulo]

    fig.tight_layout(rect=(0, 0, 1, 0.94))
    anim = FuncAnimation(fig, actualizar, frames=cuadros, interval=1000 / CUADROS_POR_SEGUNDO,
                         blit=False, repeat=True)
    return fig, anim


def guardar_mosaico(sim, carpeta=CARPETA_RESULTADOS):
    # Guarda el mosaico de instantes de la caja (PNG)
    carpeta.mkdir(exist_ok=True)
    marca = datetime.now().strftime("%Y%m%d_%H%M%S")
    ruta_mosaico = carpeta / f"caja_mosaico_{marca}.png"
    fig = mosaico_caja(sim)
    fig.savefig(ruta_mosaico, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return ruta_mosaico


def guardar_video(sim, carpeta=CARPETA_RESULTADOS):
    # Guarda el video de la evolución (MP4 si hay ffmpeg instalado; si no, GIF)
    carpeta.mkdir(exist_ok=True)
    marca = datetime.now().strftime("%Y%m%d_%H%M%S")

    fig_video, anim = animacion_caja(sim)
    if FFMpegWriter.isAvailable():
        ruta_video = carpeta / f"caja_evolucion_{marca}.mp4"
        escritor = FFMpegWriter(fps=CUADROS_POR_SEGUNDO)
    else:
        ruta_video = carpeta / f"caja_evolucion_{marca}.gif"
        escritor = PillowWriter(fps=CUADROS_POR_SEGUNDO)

    def progreso(i, n):
        print(f"\r  Generando video: cuadro {i + 1} de {n}", end="", flush=True)

    anim.save(ruta_video, writer=escritor, dpi=90, progress_callback=progreso)
    print()
    plt.close(fig_video)
    return ruta_video


# ---------------------------------------------------------------------------
# Menú interactivo
# ---------------------------------------------------------------------------

def pedir_numero(mensaje, actual, tipo=float, minimo=0):
    # Pide un número; con Enter se conserva el valor actual
    while True:
        texto = input(f"{mensaje} [{actual}]: ").strip()
        if texto == "":
            return actual
        try:
            valor = tipo(texto)
        except ValueError:
            print("  Valor no válido, intenta de nuevo.")
            continue
        if valor < minimo:
            print(f"  Debe ser mayor o igual a {minimo}.")
            continue
        return valor


def pedir_si_no(mensaje):
    # Pregunta de sí o no; con Enter se toma como "no"
    while True:
        texto = input(f"{mensaje} (s/n) [n]: ").strip().lower()
        if texto in ("", "n", "no"):
            return False
        if texto in ("s", "si", "sí"):
            return True
        print("  Escribe 's' o 'n'.")


def pedir_modo(actual):
    while True:
        texto = input(f"Modo de aplicación (u = uniforme, d = disco) [{actual}]: ").strip().lower()
        if texto == "":
            return actual
        if texto in ("u", "uniforme"):
            return "uniforme"
        if texto in ("d", "disco"):
            return "disco"
        print("  Escribe 'u' o 'd'.")


def horas_a_pasos(horas):
    return max(1, round(horas * 60 / minutos_por_paso))


def pedir_parametros_iniciales(Ns, Nr, horas, dosis, modo):
    print()
    print(f"Capacidad máxima de la caja: {capacidad_maxima} celdas")
    while True:
        Ns = pedir_numero("Bacterias sensibles", Ns, int)
        Nr = pedir_numero("Bacterias resistentes", Nr, int)
        if Ns + Nr <= capacidad_maxima:
            break
        print(f"  La suma ({Ns + Nr}) supera la capacidad ({capacidad_maxima}).")
    horas = pedir_numero("Horas a simular", horas, float, minimo=0.5)
    dosis = pedir_numero("Dosis de eritromicina en µg/mL (0 = sin antibiótico)", dosis, float)
    if dosis > 0:
        modo = pedir_modo(modo)
    return Ns, Nr, horas, dosis, modo


def menu():
    Ns, Nr = poblacion_sensible, poblacion_resistente
    horas, dosis, modo = horas_iniciales, dosis_inicial, modo_inicial

    print("Simulación de resistencia bacteriana en una caja de Petri")
    print(f"CMI sensibles = {CMI_SENSIBLE} µg/mL | CMI resistentes = {CMI_RESISTENTE} µg/mL")
    print(f"Concentración crítica: sensibles = "
          f"{concentracion_critica(prob_reproduccion_sensible, CMI_SENSIBLE):.3f} µg/mL | resistentes = "
          f"{concentracion_critica(prob_reproduccion_resistente, CMI_RESISTENTE):.3f} µg/mL")
    print(f"Prob. de mutación por división = {prob_mutacion} | "
          f"prob. de transferencia por vecina resistente = {prob_transferencia}")
    print("Presiona Enter para conservar el valor entre corchetes.")

    Ns, Nr, horas, dosis, modo = pedir_parametros_iniciales(Ns, Nr, horas, dosis, modo)
    sim = nueva_simulacion(Ns, Nr, dosis, modo)
    desde = 0
    avanzar(sim, horas_a_pasos(horas))
    mostrar_resultados(sim, desde)

    while True:
        print()
        print("¿Qué quieres hacer?")
        print("  1) Continuar (agregar más tiempo y/o más antibiótico)")
        print("  2) Reiniciar con nuevos parámetros")
        print("  3) Ver gráficas (opción de guardar CSV + PNG)")
        print("  4) Ver la caja y su evolución (opción de guardar imagen + video)")
        print("  5) Salir")
        opcion = input("Opción: ").strip()

        if opcion == "1":
            horas = pedir_numero("Horas adicionales", horas, float, minimo=0.5)
            dosis_extra = pedir_numero("Dosis adicional en µg/mL (0 = no agregar)", 0.0, float)
            if dosis_extra > 0:
                modo = pedir_modo(modo)
                agregar_antibiotico(sim, dosis_extra, modo)
                # El registro del paso actual refleja la nueva concentración
                sim["historial"][-1] = registro_actual(sim)
                sim["concentraciones"][-1] = sim["concentracion"].copy()
            desde = sim["paso"]
            avanzar(sim, horas_a_pasos(horas))
            mostrar_resultados(sim, desde)

        elif opcion == "2":
            Ns, Nr, horas, dosis, modo = pedir_parametros_iniciales(Ns, Nr, horas, dosis, modo)
            sim = nueva_simulacion(Ns, Nr, dosis, modo)
            desde = 0
            avanzar(sim, horas_a_pasos(horas))
            mostrar_resultados(sim, desde)

        elif opcion == "3":
            # Primero se muestran; solo se guardan si el usuario lo pide
            fig = graficar(sim)
            print("Cierra la ventana de la gráfica para continuar.")
            plt.show()
            plt.close(fig)

            if pedir_si_no("¿Guardar la tabla (CSV) y las gráficas (PNG)?"):
                ruta_csv, ruta_png = guardar_resultados(sim)
                print(f"Tabla guardada en:     {ruta_csv}")
                print(f"Gráficas guardadas en: {ruta_png}")
            else:
                print("No se guardó nada.")

        elif opcion == "4":
            # Se muestran el estado actual, el mosaico y la animación (sin guardar)
            fig_caja = mostrar_caja(sim)
            fig_mosaico = mosaico_caja(sim)
            fig_video, anim = animacion_caja(sim)  # "anim" debe existir mientras la ventana esté abierta
            print("Se abrieron 3 ventanas (estado actual, mosaico y animación).")
            print("Ciérralas para continuar.")
            plt.show()
            for fig in (fig_caja, fig_mosaico, fig_video):
                plt.close(fig)

            guardo_algo = False
            if pedir_si_no("¿Guardar el mosaico de la caja (PNG)?"):
                print(f"Mosaico guardado en: {guardar_mosaico(sim)}")
                guardo_algo = True
            if pedir_si_no("¿Guardar el video de la evolución?"):
                print(f"Video guardado en:   {guardar_video(sim)}")
                guardo_algo = True
            if not guardo_algo:
                print("No se guardó nada.")

        elif opcion == "5":
            print("Fin de la simulación.")
            return sim

        else:
            print("Opción no válida.")


if __name__ == "__main__":
    try:
        menu()
    except (EOFError, KeyboardInterrupt):
        print("\nFin de la simulación.")
