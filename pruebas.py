"""Pruebas de verificación del modelo.

Ejecutar con:  python pruebas.py

Cada prueba comprueba que una parte del código hace lo que el modelo dice.
No necesita librerías extra (no usa pytest).
"""

from contextlib import contextmanager

import numpy as np

import calculo as c


@contextmanager
def parametros(**valores):
    # Cambia parámetros globales de calculo.py solo durante una prueba
    originales = {k: getattr(c, k) for k in valores}
    for k, v in valores.items():
        setattr(c, k, v)
    try:
        yield
    finally:
        for k, v in originales.items():
            setattr(c, k, v)


# ---------------------------------------------------------------------------
# Condición inicial
# ---------------------------------------------------------------------------

def prueba_caja_inicial_tiene_las_poblaciones_pedidas():
    caja = c.crear_caja_petri(50, 50, 900, 100, semilla=1)
    assert caja.shape == (50, 50)
    assert c.contar(caja) == {"sensibles": 900, "resistentes": 100, "vacios": 1500}


def prueba_validaciones_rechazan_datos_invalidos():
    casos = [(0, 50, 10, 10), (50, 50, -1, 10), (50, 50, 10.5, 10), (50, 50, 2000, 600)]
    for f, col, ns, nr in casos:
        try:
            c.crear_caja_petri(f, col, ns, nr)
        except ValueError:
            continue
        raise AssertionError(f"No se rechazó {(f, col, ns, nr)}")


# ---------------------------------------------------------------------------
# Dinámica general
# ---------------------------------------------------------------------------

def prueba_misma_semilla_da_el_mismo_resultado():
    a = c.nueva_simulacion(900, 100, 0.4, "disco"); c.avanzar(a, 20)
    b = c.nueva_simulacion(900, 100, 0.4, "disco"); c.avanzar(b, 20)
    assert a["historial"] == b["historial"]
    assert np.array_equal(a["caja"], b["caja"])


def prueba_las_celdas_se_conservan():
    sim = c.nueva_simulacion(900, 100, 1.0, "uniforme"); c.avanzar(sim, 30)
    for r in sim["historial"]:
        assert r["sensibles"] + r["resistentes"] + r["vacios"] == c.capacidad_maxima


def prueba_sin_muerte_la_poblacion_nunca_baja():
    with parametros(prob_muerte_natural=0.0):
        sim = c.nueva_simulacion(500, 50, 0, "uniforme"); c.avanzar(sim, 30)
    totales = [r["sensibles"] + r["resistentes"] for r in sim["historial"]]
    assert all(x <= y for x, y in zip(totales, totales[1:]))


def prueba_la_caja_no_supera_la_capacidad():
    sim = c.nueva_simulacion(2000, 400, 0, "uniforme"); c.avanzar(sim, 20)
    assert all(r["vacios"] >= 0 for r in sim["historial"])


# ---------------------------------------------------------------------------
# Antibiótico
# ---------------------------------------------------------------------------

def prueba_efecto_es_la_mitad_en_la_cmi():
    assert abs(c.efecto_antibiotico(np.array(c.CMI_SENSIBLE), c.CMI_SENSIBLE) - 0.5) < 1e-12
    assert abs(c.efecto_antibiotico(np.array(c.CMI_RESISTENTE), c.CMI_RESISTENTE) - 0.5) < 1e-12


def prueba_antibiotico_se_reduce_a_la_mitad_en_una_vida_media():
    conc = np.full((5, 5), 8.0)
    pasos = round(c.vida_media_antibiotico_h * 60 / c.minutos_por_paso)
    for _ in range(pasos):
        conc = c.degradar_antibiotico(conc)
    assert np.allclose(conc, 4.0)


def prueba_disco_es_maximo_en_el_centro_y_simetrico():
    perfil = c.perfil_antibiotico(51, 51, 10.0, "disco")
    assert abs(perfil[25, 25] - 10.0) < 1e-12
    assert np.allclose(perfil, perfil[::-1, :]) and np.allclose(perfil, perfil[:, ::-1])
    assert perfil[0, 0] < perfil[25, 0] < perfil[25, 25]


def prueba_en_la_concentracion_critica_nacen_tantas_como_mueren():
    for prob, cmi in ((c.prob_reproduccion_sensible, c.CMI_SENSIBLE),
                      (c.prob_reproduccion_resistente, c.CMI_RESISTENTE)):
        e = c.efecto_antibiotico(np.array(c.concentracion_critica(prob, cmi)), cmi)
        nacimientos = prob * (1 - e)
        muertes = c.prob_muerte_natural + (1 - c.prob_muerte_natural) * c.prob_muerte_max_antibiotico * e
        assert abs(nacimientos - muertes) < 1e-12


def prueba_umbral_critico_separa_crecimiento_y_declive():
    # Antibiótico constante (sin degradación) y solo resistentes a baja densidad
    critica = c.concentracion_critica(c.prob_reproduccion_resistente, c.CMI_RESISTENTE)
    with parametros(vida_media_antibiotico_h=1e12, prob_mutacion=0.0, prob_transferencia=0.0):
        abajo = c.nueva_simulacion(0, 200, 0.6 * critica, "uniforme"); c.avanzar(abajo, 12)
        arriba = c.nueva_simulacion(0, 200, 1.6 * critica, "uniforme"); c.avanzar(arriba, 12)
    assert abajo["historial"][-1]["resistentes"] > 200
    assert arriba["historial"][-1]["resistentes"] < 200


def prueba_dosis_entre_umbrales_selecciona_resistentes():
    sim = c.nueva_simulacion(900, 100, 0.5, "uniforme"); c.avanzar(sim, 48)
    final = sim["historial"][-1]
    assert final["sensibles"] == 0 and final["resistentes"] > 1000


# ---------------------------------------------------------------------------
# Mutación y transferencia
# ---------------------------------------------------------------------------

def prueba_sin_mutacion_ni_transferencia_no_aparecen_resistentes():
    with parametros(prob_mutacion=0.0, prob_transferencia=0.0):
        sim = c.nueva_simulacion(1000, 0, 0, "uniforme"); c.avanzar(sim, 40)
    assert all(r["resistentes"] == 0 for r in sim["historial"])


def prueba_con_mutacion_segura_todas_las_hijas_son_resistentes():
    with parametros(prob_mutacion=1.0, prob_transferencia=0.0, prob_muerte_natural=0.0):
        sim = c.nueva_simulacion(300, 0, 0, "uniforme"); c.avanzar(sim, 1)
    final = sim["historial"][-1]
    assert final["sensibles"] == 300                     # las madres siguen siendo sensibles
    assert final["resistentes"] == final["mutaciones_acum"] > 0


def prueba_contar_vecinos():
    m = np.zeros((4, 4), dtype=bool)
    m[1, 1] = True
    k = c.contar_vecinos(m)
    assert k[1, 1] == 0                                  # una celda no es vecina de sí misma
    assert k[0, 0] == k[2, 2] == k[0, 2] == 1
    assert k.sum() == 8 and k[3, 3] == 0


def prueba_con_transferencia_segura_se_contagian_las_vecinas():
    caja = np.full((3, 3), c.SENSIBLE, dtype=np.uint8)
    caja[1, 1] = c.RESISTENTE
    with parametros(prob_transferencia=1.0, prob_mutacion=0.0, prob_muerte_natural=0.0):
        nueva, eventos = c.paso_de_tiempo(caja, np.zeros((3, 3)), np.random.default_rng(0))
    assert (nueva == c.RESISTENTE).all() and eventos["transferencias"] == 8


# ---------------------------------------------------------------------------
# Registro
# ---------------------------------------------------------------------------

def prueba_dataframe_tiene_un_renglon_por_paso():
    sim = c.nueva_simulacion(900, 100, 0.3, "uniforme"); c.avanzar(sim, 10)
    df = c.historial_a_dataframe(sim)
    assert len(df) == 11 and df.index[-1] == 10
    assert abs(df["fraccion_resistentes"].iloc[0] - 0.1) < 1e-12
    assert df["dosis_aplicada"].iloc[0] == 0.3


# ---------------------------------------------------------------------------

if __name__ == "__main__":
    pruebas = [(n, f) for n, f in globals().items() if n.startswith("prueba_") and callable(f)]
    fallidas = 0
    for nombre, funcion in pruebas:
        try:
            funcion()
            print(f"  PASA   {nombre}")
        except AssertionError as error:
            fallidas += 1
            print(f"  FALLA  {nombre}  {error}")
    print(f"\n{len(pruebas) - fallidas} de {len(pruebas)} pruebas pasaron.")
    raise SystemExit(1 if fallidas else 0)
