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

print("Capacidad máxima:", capacidad_maxima)
print("Población inicial:", poblacion_sensible + poblacion_resistente)
print("Espacios vacíos:", capacidad_maxima - poblacion_sensible - poblacion_resistente)


# Parámetros del tiempo

pasos = 60                 # n de pasos de tiempo a simular
minutos_por_paso = 30      # cada paso representa 30 minutos (tiempo de duplicación de S. pyogenes en buen medio)


# Par de reproducción (probabilidad por paso de tiempo)

prob_reproduccion_sensible = 0.30
costo_fitness = 0.15       # las resistentes se reproducen un 15 % más lento
prob_reproduccion_resistente = prob_reproduccion_sensible * (1 - costo_fitness)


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


def vecinos_vacios(caja, i, j):

    filas, columnas = caja.shape
    vacios = []
    for di, dj in VECINDAD_MOORE:
        ni, nj = i + di, j + dj
        if 0 <= ni < filas and 0 <= nj < columnas and caja[ni, nj] == VACIO:
            vacios.append((ni, nj))
    return vacios


def paso_de_tiempo(caja, p_sensible, p_resistente, rng):

    nueva = caja.copy()
    prob = {SENSIBLE: p_sensible, RESISTENTE: p_resistente}

    ocupadas = np.argwhere(caja != VACIO)
    rng.shuffle(ocupadas)

    for i, j in ocupadas:
        tipo = caja[i, j]
        if rng.random() < prob[tipo]:
            # Se revisa "nueva" para que dos bacterias no ocupen la misma celda
            vacios = vecinos_vacios(nueva, i, j)
            if vacios:
                ni, nj = vacios[rng.integers(len(vacios))]
                nueva[ni, nj] = tipo

    return nueva


def contar(caja):
    return {
        "sensibles": int(np.sum(caja == SENSIBLE)),
        "resistentes": int(np.sum(caja == RESISTENTE)),
        "vacios": int(np.sum(caja == VACIO)),
    }


def simular(caja_inicial, pasos, p_sensible, p_resistente, minutos_por_paso, rng):

    caja = caja_inicial.copy()
    estados = [caja.copy()]
    historial = [{"paso": 0, "tiempo_h": 0.0, **contar(caja)}]

    for t in range(1, pasos + 1):
        caja = paso_de_tiempo(caja, p_sensible, p_resistente, rng)
        estados.append(caja.copy())
        historial.append({
            "paso": t,
            "tiempo_h": t * minutos_por_paso / 60,
            **contar(caja),
        })

        # Si la caja se llenó, ya no puede haber más crecimiento
        if historial[-1]["vacios"] == 0:
            break

    return estados, historial


# Un solo generador para toda la simulación (reproducible con la semilla)
rng = np.random.default_rng(semilla)

caja = crear_caja_petri(
    filas=filas,
    columnas=columnas,
    Ns=poblacion_sensible,
    Nr=poblacion_resistente,
    semilla=rng
)

print("Dimensiones:", caja.shape)

estados, historial = simular(
    caja_inicial=caja,
    pasos=pasos,
    p_sensible=prob_reproduccion_sensible,
    p_resistente=prob_reproduccion_resistente,
    minutos_por_paso=minutos_por_paso,
    rng=rng
)

print()
print(f"{'Paso':>4} {'Tiempo (h)':>10} {'Sensibles':>10} {'Resistentes':>12} {'Vacíos':>7} {'% Resist.':>9}")
for registro in historial:
    poblacion = registro["sensibles"] + registro["resistentes"]
    porcentaje = 100 * registro["resistentes"] / poblacion
    print(f"{registro['paso']:>4} {registro['tiempo_h']:>10.1f} "
          f"{registro['sensibles']:>10} {registro['resistentes']:>12} "
          f"{registro['vacios']:>7} {porcentaje:>8.1f}%")
