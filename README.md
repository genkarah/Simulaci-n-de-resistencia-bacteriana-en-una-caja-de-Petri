# Resistencia bacteriana en una caja de Petri

**Simulación con un autómata celular estocástico de la competencia entre bacterias
sensibles y resistentes a la eritromicina, tomando como referencia a *Streptococcus pyogenes*.**

Proyecto educativo de la materia de Modelado y Simulación, desarrollado en Python.

<p align="center">
  <img src="docs/img/e3_disco_mosaico.png" alt="Evolución de la caja de Petri con un disco de antibiótico en el centro" width="760">
</p>

---

## Contenido

- [Autores]
- [Contacto](#contacto)
- [Licencia](#licencia)
- [Instalación y ejecución](#instalación-y-ejecución)
- [1. Introducción](#1-introducción)
- [2. Metodología](#2-metodología)
- [3. Implementación](#3-implementación)
- [4. Pruebas](#4-pruebas)
- [5. Resultados](#5-resultados)
- [6. Conclusiones](#6-conclusiones)
- [7. Bibliografía](#7-bibliografía)

---

## Autores

R. Kasandra Cortizo R.

- **Materia:** Modelado y Simulación
- **Institución:** [UNAM]
- **Fecha:** [última actualización 30/11/26]

## Contacto

- GitHub: [genkarah](https://github.com/genkarah)
- Dudas, errores o sugerencias: abre un *issue* en
  [la pestaña Issues del repositorio](https://github.com/genkarah/Simulaci-n-de-resistencia-bacteriana-en-una-caja-de-Petri/issues).

## Licencia

Este proyecto se distribuye bajo la **licencia MIT**: puedes usar, copiar,
modificar y compartir el código siempre que conserves el aviso de derechos de
autor. Consulta el archivo [LICENSE](LICENSE).

> **Nota:** es una simulación con fines educativos. No pretende predecir la
> respuesta clínica o microbiológica a una dosis real.

---

## Instalación y ejecución

### Requisitos

| Requisito | Versión | Cómo comprobarlo |
|---|---|---|
| [Python](https://www.python.org/downloads/) | **3.12 o más nueva** | `python --version` |
| [Git](https://git-scm.com/downloads) | Cualquiera (opcional) | `git --version` |

> **Windows:** al instalar Python marca la casilla **"Add python.exe to PATH"**.
> **macOS / Linux:** usa `python3` en lugar de `python` en todos los comandos.

### 1. Descargar el proyecto

**Con Git:**

```bash
git clone https://github.com/genkarah/Simulaci-n-de-resistencia-bacteriana-en-una-caja-de-Petri.git
cd Simulaci-n-de-resistencia-bacteriana-en-una-caja-de-Petri
```

**Sin Git:** en la página del repositorio presiona **Code → Download ZIP**,
descomprímelo y abre una terminal dentro de la carpeta.

### 2. Crear y activar un entorno virtual (recomendado)

```bash
python -m venv .venv
```

| Sistema | Comando para activarlo |
|---|---|
| Windows (PowerShell) | `.venv\Scripts\Activate.ps1` |
| Windows (CMD) | `.venv\Scripts\activate.bat` |
| macOS / Linux | `source .venv/bin/activate` |

La terminal mostrará `(.venv)` al inicio de la línea cuando esté activo.

### 3. Instalar las librerías

```bash
python -m pip install -r requirements.txt
```

### 4. Ejecutar

| Comando | Para qué |
|---|---|
| `python calculo.py` | **Programa principal** (simulación interactiva). |
| `python pruebas.py` | Corre las pruebas de verificación ([sección 4](#4-pruebas)). |
| `python experimentos.py` | Repite los experimentos de la [sección 5](#5-resultados) y regenera sus figuras (~1 min). |

### Uso del programa

El programa pide los datos iniciales. **Presiona Enter para conservar el valor
entre corchetes.**

```
Bacterias sensibles [900]:
Bacterias resistentes [100]:
Horas a simular [24]:
Dosis de eritromicina en µg/mL (0 = sin antibiótico) [1.0]:
Modo de aplicación (u = uniforme, d = disco) [uniforme]:
```

| Pregunta | Significado |
|---|---|
| Bacterias sensibles / resistentes | Población inicial, colocada al azar. La suma no puede pasar de 2500 (capacidad de la caja). |
| Horas a simular | Cada paso de la simulación equivale a 30 minutos. |
| Dosis | Concentración de eritromicina en µg/mL (`0` = sin antibiótico). |
| Modo | `u` = antibiótico en todo el agar; `d` = disco en el centro. |

Al terminar se muestra una tabla paso a paso, un resumen y el siguiente menú:

| Opción | Qué hace |
|---|---|
| **1 Continuar** | Sigue la misma simulación: pide horas adicionales y, si quieres, otra dosis (se suma a lo que queda en el agar). |
| **2 Reiniciar** | Empieza una simulación nueva con otros valores. |
| **3 Ver gráficas** | Muestra N_s(t), N_r(t), fracción de resistentes, antibiótico y eventos de mutación/transferencia. Al cerrar pregunta si quieres guardar CSV + PNG. |
| **4 Ver la caja** | Muestra el estado actual, un mosaico de 6 instantes y una animación. Al cerrar pregunta si quieres guardar el mosaico y/o el video. |
| **5 Salir** | Termina el programa. |

Las ventanas de las gráficas pausan el programa: ciérralas para volver al menú.
Lo que decidas guardar se escribe en `resultados/` (CSV, PNG y GIF, o MP4 si tienes
[ffmpeg](https://ffmpeg.org/)). Los supuestos del modelo (probabilidades, CMI,
vida media, etc.) se pueden cambiar al inicio de `calculo.py` (ver [tabla 1](#tabla-1)).

### ¿Cómo se ven los resultados?

Estas imágenes son ejemplos reales generados con el programa.

#### Gráficas (opción 3)

Simulación con **900 sensibles + 100 resistentes** y **20 µg/mL** de eritromicina
uniforme durante 48 h.

<p align="center">
  <img src="docs/img/ejemplos/graficas_dosis_20_uniforme.png" alt="Gráficas de una simulación con 20 µg/mL" width="700">
</p>

Cómo leer cada panel:

1. **Número de bacterias:** las sensibles (azul) desaparecen a las 8.5 h y las
   resistentes (naranja) a las 12.5 h: la caja queda estéril.
2. **Fracción de resistentes:** sube hasta 100 % porque las sensibles mueren
   primero; la línea se corta cuando ya no queda ninguna bacteria.
3. **Eritromicina:** la concentración baja con el tiempo (vida media de 10 h).
   Mientras está por encima de la línea naranja (crítica de las resistentes)
   también mueren las resistentes. Al cruzarla (~16 h) ya no quedaba ninguna.
4. **Nuevas resistentes:** no hubo mutaciones ni transferencias, porque el
   antibiótico frenó las divisiones.

#### Animación de la caja (opción 4)

Simulación con **1000 sensibles + 100 resistentes** y **8 µg/mL** uniforme
durante 24 h. A la izquierda se ve la caja (beige = vacío, azul = sensible,
naranja = resistente) y a la derecha las curvas avanzando en el tiempo.

<p align="center">
  <img src="docs/img/ejemplos/video_dosis_8_uniforme.gif" alt="Animación de la caja con 8 µg/mL" width="760">
</p>

#### Mosaico de la caja (opción 4)

La misma simulación en 6 instantes, útil para un reporte impreso.

<p align="center">
  <img src="docs/img/ejemplos/mosaico_dosis_8_uniforme.png" alt="Mosaico de la caja con 8 µg/mL" width="760">
</p>

Aquí 8 µg/mL es **suficiente para las sensibles pero no para las resistentes**:

- **0 a 5 h:** mueren casi todas las sensibles. Las resistentes también bajan
  (de 100 a 77) porque durante las primeras ~3 h la dosis está por encima de su
  concentración crítica (6.44 µg/mL); después, aunque ya pueden crecer, el
  antibiótico todavía las frena.
- **5 a 10 h:** las sensibles se extinguen y las resistentes sobreviven en
  grupos pequeños y aislados.
- **10 a 24 h:** cada sobreviviente forma una **colonia** que crece hacia el agar
  vacío, hasta ocupar 1513 celdas. Es un **rebrote**: el tratamiento eliminó a las
  sensibles, pero dejó la caja libre para las resistentes.



---

## 1. Introducción

La **resistencia a los antimicrobianos** ocurre cuando una bacteria deja de
responder a un antibiótico que antes la inhibía. Su origen es evolutivo: en una
población hay variantes resistentes (que surgen por **mutación** o se adquieren
por **transferencia horizontal de genes**) y el antibiótico funciona como una
**presión de selección** que elimina a las sensibles y deja el espacio y los
nutrientes libres para las resistentes.

***Streptococcus pyogenes*** (estreptococo del grupo A) causa faringitis, impétigo
y otras infecciones. Los **macrólidos** como la **eritromicina** se usan como
alternativa en pacientes alérgicos a la penicilina. La eritromicina se une a
la subunidad ribosomal 50S e inhibe la síntesis de proteínas, por lo que su efecto
es principalmente **bacteriostático** (frena el crecimiento más que matar). En
*S. pyogenes* la resistencia se debe sobre todo a dos mecanismos [3]:

- **Genes *erm*** (p. ej. *erm(B)*): metilan el ARN ribosomal 23S e impiden la
  unión del fármaco (resistencia alta, fenotipo MLS<sub>B</sub>).
- **Genes *mef(A)*:** codifican una bomba de expulsión (resistencia moderada,
  fenotipo M, con CMI típicas de 1 a 32 µg/mL).

Estos genes pueden viajar en elementos móviles como el transposón conjugativo
**Tn916**, lo que permite que una bacteria se los pase a otra por contacto.

Mantener la resistencia tiene un **costo de adaptación** (*fitness cost*): sin
antibiótico, las resistentes suelen crecer más lento que las sensibles [2]. Por
otro lado, se ha demostrado que incluso concentraciones **por debajo de la CMI**
de las sensibles pueden seleccionar resistentes [4], y que existe una **ventana
de selección** de concentraciones que eliminan a las sensibles pero no a las
resistentes [5].

Para estudiar estas ideas se usa un **autómata celular**: un modelo discreto en
el que el espacio es una cuadrícula, cada celda tiene un estado y el estado cambia
con reglas locales que dependen de sus vecinas [6]. Es apropiado para una caja de
Petri porque las bacterias crecen en una superficie, compiten por espacio con sus
vecinas inmediatas y el antibiótico puede variar de un lugar a otro.

### Objetivo general

Implementar un autómata celular estocástico donde cada celda representa una
bacteria sensible, una bacteria resistente o un espacio vacío, para simular y
visualizar cómo cambian ambas poblaciones bajo distintos esquemas de eritromicina.

### Objetivos específicos

1. Modelar crecimiento, competencia por espacio y muerte de ambas poblaciones,
   incluyendo el costo de fitness de la resistencia.
2. Modelar el efecto dependiente de la concentración de la eritromicina, su
   degradación y su distribución espacial (uniforme o en disco).
3. Incluir la aparición de resistencia por mutación y transferencia horizontal.
4. Registrar, graficar y animar la evolución de la caja.
5. Identificar los rangos de dosis que no tienen efecto, que seleccionan
   resistentes y que eliminan ambas poblaciones.

---

## 2. Metodología

### 2.1 Espacio y estados

La caja de Petri es una matriz de **50 × 50 = 2500 celdas**. Cada celda tiene uno
de tres estados:

| Valor | Estado | Color |
|---|---|---|
| 0 | Vacío (agar) | beige |
| 1 | Bacteria sensible (S) | azul |
| 2 | Bacteria resistente (R) | naranja |

- **Vecindad de Moore:** cada celda interactúa con sus 8 vecinas.
- **Bordes cerrados:** las celdas fuera de la matriz no existen (pared de la
  caja), por lo que no se usan bordes periódicos.
- **Condición inicial:** N_s sensibles y N_r resistentes en posiciones aleatorias
  distintas.

### 2.2 Tiempo

El tiempo es discreto: **cada paso representa Δt = 30 min**, del orden del tiempo
de duplicación de *S. pyogenes* en un medio favorable. Las probabilidades del
modelo son probabilidades por paso.

### 2.3 Reglas de cada paso

En cada paso se aplican, en este orden:

1. **Muerte.** Cada bacteria muere con probabilidad

   ```math
   p_m = \mu_0 + (1-\mu_0)\,\mu_{max}\,E(C)
   ```

   donde μ₀ es la muerte natural, μ_max la muerte máxima causada por el
   antibiótico y E(C) el efecto del antibiótico en su celda.

2. **Reproducción.** Las sobrevivientes se recorren en **orden aleatorio**
   (actualización asíncrona). Cada una intenta dividirse con probabilidad

   ```math
   p_b = b_i\,\bigl(1-E(C)\bigr), \qquad b_R = b_S\,(1-c)
   ```

   donde *c* es el costo de fitness. Si tiene al menos una vecina vacía, la hija
   ocupa una elegida al azar; si está rodeada, no se divide (**competencia por
   espacio**). Las hijas nacidas en el paso no se dividen hasta el siguiente.

3. **Mutación.** Cuando una sensible se divide, su hija nace resistente con
   probabilidad *m*.

4. **Transferencia horizontal.** Una sensible con *k* vecinas resistentes se
   vuelve resistente con probabilidad

   ```math
   p_t = 1-(1-\tau)^k
   ```

5. **Degradación del antibiótico.**

   ```math
   C(t+\Delta t) = C(t)\cdot 2^{-\Delta t / t_{1/2}}
   ```

### 2.4 Efecto del antibiótico

El efecto se modela con una **curva de Hill** (modelo farmacodinámico E<sub>max</sub>) [7]:

```math
E(C) = \frac{C^h}{C^h + \text{CMI}^h}
```

E vale 0 sin antibiótico, 0.5 cuando la concentración es igual a la CMI y tiende a
1 a concentraciones altas. Cada tipo usa su propia CMI. El antibiótico actúa de dos
formas: **frena la división** (efecto bacteriostático) y **aumenta la muerte**.

**Distribución espacial:**

- **Uniforme:** la misma concentración C₀ en toda la caja.
- **Disco:** perfil gaussiano desde el centro, $`C(d) = C_0\, e^{-d^2/(2\sigma^2)}`$,
  donde *d* es la distancia al centro y σ = 12 celdas.

Si se agregan dosis nuevas, se **suman** a la concentración que queda.

### 2.5 Concentración crítica

Una población disminuye cuando mueren más bacterias de las que nacen. Igualando
nacimientos y muertes (con espacio libre):

```math
b_i\,(1-E^*) = \mu_0 + (1-\mu_0)\,\mu_{max}\,E^*
\quad\Rightarrow\quad
E^* = \frac{b_i - \mu_0}{b_i + (1-\mu_0)\,\mu_{max}}
```

y despejando de la curva de Hill:

```math
C^* = \text{CMI}\left(\frac{E^*}{1-E^*}\right)^{1/h}
```

| Tipo | E* | C* (µg/mL) | C* / CMI |
|---|---|---|---|
| Sensibles | 0.435 | **0.105** | 0.88 |
| Resistentes | 0.393 | **6.44** | 0.80 |

Por debajo de C* la población puede crecer; por encima, decrece. El intervalo
entre ambos valores es la **ventana de selección** del modelo.

### 2.6 Parámetros

<a id="tabla-1"></a>**Tabla 1.** Parámetros del modelo (variables al inicio de `calculo.py`).

| Símbolo | Variable | Valor | Justificación |
|---|---|---|---|
| — | `filas`, `columnas` | 50 × 50 | Tamaño manejable para visualizar y simular rápido. |
| Δt | `minutos_por_paso` | 30 min | Orden del tiempo de duplicación de *S. pyogenes*. |
| b_S | `prob_reproduccion_sensible` | 0.30 | Supuesto del modelo. |
| c | `costo_fitness` | 0.15 | Las resistentes se dividen 15 % menos [2]. |
| μ₀ | `prob_muerte_natural` | 0.02 | Supuesto; permite recambio en la caja llena. |
| CMI_S | `CMI_SENSIBLE` | 0.12 µg/mL | Por debajo del punto de corte de sensibilidad de EUCAST [1]. |
| CMI_R | `CMI_RESISTENTE` | 8 µg/mL | Dentro del rango del fenotipo M (*mef(A)*) [3]. |
| h | `COEF_HILL` | 2 | Respuesta gradual alrededor de la CMI [7]. |
| μ_max | `prob_muerte_max_antibiotico` | 0.35 | Bajo, por ser un fármaco principalmente bacteriostático. |
| t₁/₂ | `vida_media_antibiotico_h` | 10 h | Supuesto del modelo. |
| σ | `radio_disco` | 12 celdas | Supuesto del modelo. |
| m | `prob_mutacion` | 10⁻³ | **Aumentada** respecto a la realidad (~10⁻⁸) para que los eventos sean visibles en 2500 celdas. |
| τ | `prob_transferencia` | 5 × 10⁻⁴ | **Aumentada** por la misma razón. |
| — | `semilla` | 42 | Semilla aleatoria para resultados reproducibles. |

### 2.7 Supuestos y limitaciones

- Una celda representa una bacteria (o una microcolonia) y no hay movimiento.
- Los nutrientes no se agotan; el único recurso limitado es el espacio.
- El antibiótico no se difunde con el tiempo, solo se degrada.
- Las tasas de mutación y transferencia están aumentadas, y varios parámetros son
  supuestos razonables, no mediciones. Los resultados son **cualitativos**.

---

## 3. Implementación

### 3.1 Archivos

```
├── calculo.py           # modelo, menú, gráficas y animación (programa principal)
├── pruebas.py           # pruebas de verificación del modelo
├── experimentos.py      # experimentos de la sección 5 (genera docs/)
├── requirements.txt     # librerías necesarias
├── docs/
│   ├── img/             # figuras de los resultados
│   └── datos/           # tablas (CSV) de los experimentos
├── resultados/          # archivos que el usuario decide guardar desde el menú
├── LICENSE
└── README.md
```

### 3.2 Herramientas

| Librería | Uso |
|---|---|
| **NumPy**  | Matriz de la caja, números aleatorios y cálculos vectorizados (muerte, efecto del antibiótico, conteo de vecinas). |
| **pandas**  | Tabla del historial y exportación a CSV. |
| **Matplotlib** | Gráficas, imagen de la caja con 3 colores y animación. |
| **Pillow** | Escritura del video en formato GIF. |



El estado completo de una simulación se guarda en un diccionario `sim` con la
caja actual, la concentración, el generador aleatorio, el historial de conteos,
la caja y la concentración de cada paso (para la animación) y las dosis aplicadas.

### 3.3 Flujo de un paso de tiempo

```mermaid
flowchart LR
    A[Caja en t] --> B[Efecto E de cada celda<br/>según su tipo y C]
    B --> C[Muerte<br/>vectorizada]
    C --> D[Reproducción en orden<br/>aleatorio + mutación]
    D --> E[Transferencia<br/>horizontal]
    E --> F[Degradar<br/>antibiótico]
    F --> G[Caja en t + Δt<br/>y registro]
```

### Historial de desarrollo

| Módulo | Contenido |
|---|---|
| 1 | Configuración del entorno y matriz que representa la caja de Petri. |
| 2 | Paso del tiempo: división hacia celdas vacías vecinas y registro de cada paso. |
| 3 | Antibiótico, menú interactivo y concentración crítica. |
| 4 | Mutación y transferencia horizontal. |
| 5 | Registro con pandas y gráficas de N_s(t), N_r(t) y fracción de resistentes. |
| 6 | Visualización de la caja con 3 colores, mosaico y video; guardado opcional. |

---

## 4. Pruebas

Para comprobar que el modelo se parece a la realidad, sus resultados se
compararon con dos estudios experimentales:

**1. Concentración mínima selectiva (Gullberg et al., 2011 [4]).** Ese estudio puso
a competir bacterias sensibles contra resistentes y encontró que las resistentes
empiezan a ganar a concentraciones de **1/4 a 1/230 de la CMI** de las sensibles.
Al repetir el mismo ensayo en el modelo (100 S + 100 R, 20 repeticiones), las
resistentes empiezan a ganar a **≈ 0.03 µg/mL, es decir ≈ 1/4 de la CMI**, dentro
del rango experimental.

**2. Patrón espacial (Baym et al., 2016 [8]).** En el experimento *MEGA-plate*, las
bacterias resistentes aparecieron en el borde de las zonas con antibiótico y
desde ahí las invadieron. En el experimento del disco (E3) ocurre lo mismo: las
resistentes sobreviven en la periferia y avanzan hacia el centro conforme el
antibiótico se degrada. Esta comparación es **cualitativa** (de patrón, no de
números).

**3. Limitaciones.** Los tiempos absolutos (por ejemplo, horas para llenar la caja)
dependen de parámetros supuestos y no se han comparado con curvas de crecimiento
reales de *S. pyogenes*. Las tasas de mutación y transferencia están aumentadas a
propósito, y la CMI de las resistentes representa solo un tipo de cepa (*mef(A)*).
Por eso los resultados se deben interpretar de forma **cualitativa**.

---

## 5. Resultados

Todos los resultados se obtienen con `python experimentos.py`, que repite cada
experimento con **10 semillas aleatorias** (1 a 10). Las tablas completas están en
[`docs/datos/`](docs/datos/).

### E1. Crecimiento sin antibiótico

900 sensibles + 100 resistentes, 48 h, sin eritromicina.

<p align="center"><img src="docs/img/e1_sin_antibiotico.png" alt="Crecimiento sin antibiótico" width="820"></p>

| Medida (10 corridas) | Media | Mínimo | Máximo |
|---|---|---|---|
| Tiempo para ocupar el 95 % de la caja | 2.7 h | 2.5 h | 3.0 h |
| % de resistentes a las 24 h | 9.2 % | 7.5 % | 10.6 % |
| % de resistentes a las 48 h | 9.3 % | 6.8 % | 11.5 % |

- La población sigue una curva **logística**: crece rápido mientras hay espacio y
  se estabiliza cerca de la capacidad (≈ 2490 bacterias, con recambio por muerte
  natural). La ecuación logística no se programó; surge de la regla local
  "solo te divides si hay espacio".
- Sin antibiótico, la fracción de resistentes **baja ligeramente** (de 10 % a
  ≈ 9 %) por su costo de fitness. Una vez llena la caja la proporción casi se
  congela, porque solo hay divisiones cuando alguna bacteria muere.

### E2. Barrido de dosis

900 S + 100 R, dosis uniforme al inicio, 24 h, 10 corridas por dosis.

<p align="center"><img src="docs/img/e2_barrido_dosis.png" alt="Población final según la dosis" width="820"></p>

| Dosis (µg/mL) | Sensibles (media) | Resistentes (media) | % resistentes | Cajas estériles (de 10) |
|---|---|---|---|---|
| 0 | 2267 | 229 | 9.2 % | 0 |
| 0.05 | 2053 | 443 | 17.7 % | 0 |
| 0.1 | 1066 | 1425 | 57.2 % | 0 |
| 0.2 | 8 | 2485 | 99.7 % | 0 |
| 0.5 – 4 | 0 | ≈ 2490 | 100 % | 0 |
| 8 | 0 | 1473 | 100 % | 0 |
| 12 | 0 | 87 | 100 % | 3 |
| 16 | 0 | 8 | 100 % | 7 |
| 24 y 32 | 0 | 0 | — | 10 |

Se distinguen cuatro zonas:

1. **Dosis 0:** sin selección.
2. **Por debajo de la concentración crítica de las sensibles (0.05 – 0.1 µg/mL):**
   la dosis no mata a las sensibles, pero las **frena** lo suficiente para que la
   fracción de resistentes pase de 9 % a 18 – 57 %. Es el fenómeno de
   **selección a concentraciones sub-CMI** [4].
3. **Ventana de selección (≈ 0.2 – 4 µg/mL):** las sensibles se extinguen y las
   resistentes **llenan la caja**. Toda dosis en este rango empeora el problema [5].
4. **Por encima de la concentración crítica de las resistentes (≥ 8 µg/mL):** las
   resistentes también disminuyen; con 24 µg/mL o más se esterilizan las 10 cajas.
   Entre 8 y 16 µg/mL el resultado es variable: algunas resistentes sobreviven y
   **rebrotan** cuando el antibiótico se degrada.

### E3. Disco de antibiótico (halo de inhibición)

900 S + 100 R crecen 6 h sin antibiótico; después se coloca un disco de
20 µg/mL en el centro y se simulan 18 h más.

<p align="center"><img src="docs/img/e3_disco_mosaico.png" alt="Halo de inhibición alrededor del disco" width="760"></p>

- Se forma una **zona de inhibición** alrededor del disco, parecida a la de un
  antibiograma. El círculo naranja punteado marca dónde la concentración es igual
  a la crítica de las resistentes.
- Las sensibles mueren en toda la caja (la concentración en los bordes también
  supera su umbral), mientras que las resistentes **sobreviven en la periferia**.
- Al degradarse el antibiótico, el límite letal **se encoge** y las resistentes
  avanzan hacia el centro. Al final quedan 1967 resistentes, 0 sensibles y un
  hueco central de 533 celdas.

### E4. Origen de la resistencia

1000 sensibles y **0 resistentes**; 24 h sin antibiótico y después 0.4 µg/mL
durante 24 h.

<p align="center"><img src="docs/img/e4_origen_resistencia.png" alt="Aparición y selección de resistentes" width="720"></p>

| Semilla | Mutaciones | Transferencias | R antes del antibiótico | S final | R final |
|---|---|---|---|---|---|
| 1 | 3 | 0 | 1 | 0 | 399 |
| 2 | 6 | 1 | 5 | 0 | 1261 |
| 3 | 5 | 1 | 7 | 0 | 1302 |
| 4 | 5 | 1 | 3 | 0 | 840 |
| 5 | 1 | 0 | 1 | 0 | 219 |
| 6 | 6 | 0 | 6 | 4 | 1082 |
| 7 | 5 | 0 | 4 | 0 | 1130 |
| 8 | 8 | 0 | 9 | 0 | 1745 |
| 9 | 3 | 1 | 4 | 0 | 899 |
| 10 | 7 | 2 | 11 | 0 | 1240 |

- Sin antibiótico aparecen entre 1 y 11 resistentes por mutación (y algunas por
  transferencia), pero **no se expanden**: son menos del 0.5 % de la población.
- Al aplicar el antibiótico, en las **10 corridas** las resistentes que ya
  existían sobreviven y repueblan la caja, aunque al principio fueran solo 1 a 11.
  El antibiótico **no crea** la resistencia: **selecciona** la que ya había.
- El número final de resistentes depende de cuántas había y de dónde estaban;
  la variabilidad entre semillas muestra el carácter **estocástico** del proceso.

---

## 6. Conclusiones

1. Un autómata celular con reglas locales sencillas reproduce comportamientos
   conocidos: **crecimiento logístico** por competencia de espacio, **costo de
   fitness** de la resistencia y **halo de inhibición** alrededor de un disco.
2. El resultado de un tratamiento depende de la dosis respecto a las
   **concentraciones críticas** de cada tipo, que en este modelo se pueden
   calcular analíticamente (0.105 y 6.44 µg/mL) y se confirmaron por simulación.
3. Existe una **ventana de selección** amplia (≈ 0.2 – 4 µg/mL) en la que el
   antibiótico elimina a las sensibles y deja la caja a las resistentes. Incluso
   dosis **por debajo** de la CMI de las sensibles aumentan la fracción de
   resistentes.
4. Para eliminar a las resistentes se necesita mantener la concentración por
   encima de su umbral el tiempo suficiente; si el antibiótico se degrada antes,
   las sobrevivientes **rebrotan**. En la clínica, ante una cepa resistente a
   macrólidos lo indicado es cambiar de antibiótico, no aumentar la dosis .
5. La resistencia puede **surgir sola** por mutación o transferencia, pero se
   mantiene rara mientras no hay antibiótico; el antibiótico es el que la vuelve
   dominante.


---

## 7. Bibliografía

1. European Committee on Antimicrobial Susceptibility Testing (EUCAST). (2024).
   *Breakpoint tables for interpretation of MICs and zone diameters* (Versión 14.0).
   https://www.eucast.org/clinical_breakpoints
2. Andersson, D. I., & Hughes, D. (2010). Antibiotic resistance and its cost:
   is it possible to reverse resistance? *Nature Reviews Microbiology, 8*(4),
   260–271. https://doi.org/10.1038/nrmicro2319
3. Leclercq, R. (2002). Mechanisms of resistance to macrolides and lincosamides:
   nature of the resistance elements and their clinical implications.
   *Clinical Infectious Diseases, 34*(4), 482–492. https://doi.org/10.1086/324626
4. Gullberg, E., Cao, S., Berg, O. G., Ilbäck, C., Sandegren, L., Hughes, D., &
   Andersson, D. I. (2011). Selection of resistant bacteria at very low antibiotic
   concentrations. *PLoS Pathogens, 7*(7), e1002158.
   https://doi.org/10.1371/journal.ppat.1002158
5. Drlica, K. (2003). The mutant selection window and antimicrobial resistance.
   *Journal of Antimicrobial Chemotherapy, 52*(1), 11–17.
   https://doi.org/10.1093/jac/dkg269
6. Wolfram, S. (1983). Statistical mechanics of cellular automata.
   *Reviews of Modern Physics, 55*(3), 601–644.
   https://doi.org/10.1103/RevModPhys.55.601
7. Regoes, R. R., Wiuff, C., Zappala, R. M., Garner, K. N., Baquero, F., &
   Levin, B. R. (2004). Pharmacodynamic functions: a multiparameter approach to
   the design of antibiotic treatment regimens. *Antimicrobial Agents and
   Chemotherapy, 48*(10), 3670–3676. https://doi.org/10.1128/AAC.48.10.3670-3676.2004
8. Baym, M., Lieberman, T. D., Kelsic, E. D., Chait, R., Gross, R., Yelin, I., &
   Kishony, R. (2016). Spatiotemporal microbial evolution on antibiotic landscapes.
   *Science, 353*(6304), 1147–1151. https://doi.org/10.1126/science.aag0822
