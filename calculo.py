import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm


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
        print("  3) Salir")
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
            print("Fin de la simulación.")
            return sim

        else:
            print("Opción no válida.")


if __name__ == "__main__":
    try:
        menu()
    except (EOFError, KeyboardInterrupt):
        print("\nFin de la simulación.")
