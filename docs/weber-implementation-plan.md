# Plan de implementación: separación espacial con funciones de transferencia locales

**Objetivo:** completar dentro del visualizador existente la propuesta de Weber
et al., *Topology-controlled Volume Rendering* (2006): representar de forma
independiente regiones topológicamente distintas que comparten valores o rangos
HU, asignándoles funciones de transferencia (TF) locales.

Este documento es el encargo para los agentes implementadores. La entrega es el
flujo habitual **CT ↔ árbol 2D ↔ volumen ↔ edición de TF**, no una demostración
separada ni un nuevo “modo Weber”. Reutilizar y corregir la implementación actual.

## 1. Resultado que debe poder conseguir el usuario

1. Cargar un volumen y construir su contour tree trilineal.
2. Localizar dos regiones espacialmente distintas que comparten un rango escalar.
3. Seleccionar sus regiones topológicas desde el corte, el volumen o el árbol.
4. Darles TF independientes: mostrar una y hacer transparente la otra, o darles
   colores diferentes, **sin cambiar los HU originales ni usar etiquetas para
   decidir la pertenencia topológica**.
5. Trabajar sobre un árbol simplificado para interacción y recuperar detalles
   conservando las ediciones locales.
6. Cuando solicite una cancelación topológica, visualizar la modificación
   dinámica del campo descrita en las secciones IV y VII.B del paper, y poder
   revertirla.

La condición de separación es topológica: a un mismo isovalor, contornos
desconectados pueden recibir apariencias independientes. La distancia espacial
por sí sola no garantiza contornos distintos. Esta condición **no debe usarse
como excusa para cerrar un fallo sin comprobar la correspondencia CT–árbol**.

No se exige “una rama = un órgano”. Tampoco basta colorear etiquetas del dataset,
aplicar una máscara rectangular o comparar intervalos HU.

### Decisiones del usuario

- Conservar la visualización del árbol **2D** y su interacción, que son parte
  propia de la herramienta.
- Eliminar **3D graph** del flujo médico.
- Eliminar el panel **DVR quality...** y sus opciones lentas de la interfaz
  cotidiana; conservar como base la calidad visual actual.
- No sustituir HU por otro campo ni sustituir los árboles por otro método.
- No reescribir desde cero código que ya resuelva correctamente una parte.
- Completar el método y sus resultados verificables; no limitarse a añadir un
  apartado, botón o explicación sobre Weber.

## 2. Fuente y alcance de fidelidad

Fuente primaria local:
`WeberDillardCarrPascucciHamann2006RevisionFinal07142006.pdf`.
Las páginas siguientes son las numeradas en el artículo.

Leer el PDF, incluidas figuras y fórmulas. El Markdown extraído junto al PDF
mezcla columnas y contiene errores de extracción; no copiar pseudocódigo o
ecuaciones de él sin contrastarlos.

| Parte del paper | Requisito de esta entrega |
|---|---|
| I–II, pp. 1–3 | Entender separación por contornos, TF locales y jerarquía; no confundir con segmentación anatómica |
| III, p. 4; fig. 1 | Campo trilineal, zonas por arcos, descomposición jerárquica por ramas y TF heredadas |
| IV, pp. 4–5; fig. 2 | Cancelación mejorada mediante tubos, obstáculos y alternativas de escalado/aplanamiento |
| V, pp. 6–7; figs. 3–4; algoritmo 1 | Clasificación de una posición continua por caminos monótonos y búsqueda de rama |
| VI, p. 7 | Selección desde DVR, corte y árbol; edición de TF con referencia al eje escalar |
| VII.A, p. 7 | Implementación GPU de clasificación y TF local por muestra |
| VII.B, pp. 7–8; figs. 5–6 | Tablas de tubos, mezcla, tubo aplicable y composición/reversión de scale–bias |
| VIII, pp. 8–11; figs. 7–12 | Demostraciones reproducibles de separación, simplificación y rendimiento |
| IX, p. 10 | Distinguir resultados implementados de trabajo futuro del artículo |

**Adaptaciones explícitas:** usar OpenGL/GLSL y buffers modernos en lugar de Cg,
NV40 y texturas 2D usadas como arrays por restricciones de 2006. Mantener el
árbol 2D propio en lugar de TOPORRERY/3D. No es necesario reproducir hardware,
FPS históricos ni una imagen idéntica píxel a píxel.

La incorporación de cambios de género, vistas explotadas y otras propuestas de
la sección IX son trabajo futuro del paper, no condiciones para reproducir su
método publicado. No añadirlas al alcance por interpretar “todo el paper”
como todas sus posibilidades futuras.

## 3. Inventario inicial: reutilizar antes de implementar

Inspección realizada el 2026-11-16. **Presencia de código no equivale a aceptación
end-to-end.** Cada agente debe confirmar estos puntos en el checkout que recibe.

| Área | Base existente | Estado y trabajo requerido |
|---|---|---|
| Campo nativo | `src/medical/TrilinearField.cpp`, `include/topology/medical/TrilinearField.hpp` | Interpolación tensorial y `TrilinearCell::bracket`, identificado como algoritmo 1; reutilizar |
| Construcción | `src/medical/TrilinearProductionTree.cpp`, `src/medical/TrilinearImplicitGraph.*`, `src/medical/TrilinearCellKernel.cpp` | Constructor trilineal y predicados; verificar con referencia y casos discriminantes |
| Clasificación CPU | `src/medical/TrilinearProductionSample.cpp` | Algoritmo 1 exacto y búsqueda de arco/nodo; conservar como oráculo de lookup, no como única prueba independiente del árbol |
| Ramas | `src/medical/ContourBranches.cpp`, `src/medical/TrilinearExploration.cpp` | Jerarquía y medidas; revisar prioridad de construcción frente a filtro posterior |
| Medidas continuas | `src/medical/TrilinearContinuousMeasures.cpp` | Cotas conservadoras; no presentarlas como integración exacta terminada |
| TF/herencia | `include/topology/graphics/BranchTransfer.hpp` | Overrides y herencia desde representante visible; comprobar preservación de ediciones |
| CPU material/rayo | `src/medical/TrilinearRay.cpp` | Consulta de material y referencia de composición; extender, no duplicar |
| GPU | `shaders/volume.frag`, `src/graphics/VolumeTrilinear.cpp`, `src/graphics/VolumeRenderer.cpp` | Lookup trilineal y tablas TF presentes; verificar clasificación, material y resultado final |
| Interacción | `src/app/MedicalView.cpp`, `MedicalBranches.cpp`, `MedicalRegions.cpp`, `MedicalTrilinear.cpp` | Enlace CT/árbol, selección y editor local presentes, pero fragmentados en varios paneles |
| Calidad y gráfico | `src/app/MedicalDisplay.cpp`, `include/topology/graphics/VolumeRenderSettings.hpp` | Retirar opciones indicadas y preservar perfil visual base |
| Tubos de cancelación | `docs/weber-trilinear-model.md` | Documentados como función separada pendiente; no se verificó una implementación completa de IV/VII.B |

### Hallazgos concretos que condicionan el plan

1. `TrilinearExploration` construye `ContourBranches` usando persistencia como
   métrica; después `representatives(...)` filtra por persistencia, soporte o
   hipervolumen. **Filtrar una jerarquía construida por persistencia no demuestra
   una descomposición construida con prioridad por hipervolumen**, como se usa
   en los resultados de Weber.
2. `BranchTransfer::source` empieza en el representante visible. Una TF local
   guardada puede quedar temporalmente sustituida por la del grupo; eso debe
   mostrarse y probarse, no confundirse con pertenencia original.
3. `optical` en el shader normaliza con `windowCenter/windowWidth` comunes.
   El editor trilineal también usa `topologyCenter_/topologyWidth_` comunes.
   Auditar si la edición que parece “local” mueve el dominio escalar de todas las
   TF. No declarar un fallo sin reproducirlo.
4. La selección usa un resaltado dorado y puede atenuar contexto. **Ese resaltado
   no prueba que las TF locales estén funcionando.** Las demostraciones deben
   verse también con resaltado, guías, banda HU y aislamiento desactivados.
5. La GPU declara muestras inciertas; el fallback CPU de consultas no implica
   que todos los píxeles del DVR se hayan resuelto.
6. La captura aportada por el usuario mostraba `Own branches`, rama original
   `325774`, con `2 489 322` muestras. No atribuirlo automáticamente a grupos
   visibles ni asumir que es un bug. El ID solo vale para ese árbol/dominio.

## 4. Contrato de datos y separación de responsabilidades

Mantener una única cadena de autoridad:

```text
CT original + caja de análisis + interpolante trilineal
    → contour tree completo
    → región original (arco/nodo) y rama original
    → jerarquía / representante de interacción
    → origen efectivo de TF
    → RGB + extinción
    → composición del DVR
```

La cancelación explícita añade una transformación de valores para visualización:

```text
HU original + región original
    → estado de cancelaciones (scale–bias + tubos)
    → valor de visualización transformado
    → TF efectiva + composición
```

- No sobrescribir `MedicalVolume::density`, HU exportados o CT de referencia.
- Mantener distinguibles HU original y valor transformado.
- La caja rectangular define el dominio. Las etiquetas pueden anotarlo o ayudar
  a proponer una caja, pero no eliminar tejido interior para fabricar separación.
- Respetar centros nativos, offset del recorte y transformación a coordenadas
  del paciente; no introducir un desplazamiento de medio vóxel.
- Mantener separados: **selección**, **agrupación visual**, **edición de TF** y
  **cancelación topológica**. Ocultar una rama no cancela un par crítico.
- Separar identidad de región original, ID de rama de la jerarquía y
  representante visible. Si se reconstruye una jerarquía, no reutilizar IDs
  antiguos como si fueran estables.
- No introducir otro renderer o almacenamiento de TF paralelo para el paper.
  Los nuevos componentes deben alimentar los caminos existentes.

## 5. Secuencia de implementación

Dependencias principales:

```text
P0 → P1 → P2 → P3 → P4 → P5 → P6 → P7 → P8
          └──────── limpieza UI tras congelar el perfil base ────────┘
```

P1–P4 entregan la capacidad central de separación espacial. P5–P6 completan la
simplificación del artículo. No declarar “Weber completo” al terminar P4.
No exigir que falle algo para avanzar: si una capacidad existente pasa su
aceptación, conservarla y entregar su evidencia.

### P0 — Congelar referencia y reproducir el problema

**Trabajo**

- Registrar commit, compilador, GPU, parámetros, caso, hash del volumen, caja,
  interpolante, criterio de ramas y ajustes visuales.
- Capturar el perfil actual satisfactorio antes de quitar `DVR quality...`.
  El default actual `anatomical()` no usa sombras/AO y parte de paso 0.5; no
  asumir que coincide con la sesión del usuario sin comprobarlo.
- Preparar un recorrido con dos posiciones A/B de HU iguales o próximos.
  Guardar coordenadas originales y locales, no solo IDs o capturas.
- Añadir o reutilizar diagnóstico consultable para:
  `posición → HU → arco/nodo → rama original → representante → TF efectiva`.
  Incluir resultado CPU/GPU y estado de incertidumbre.
- Reproducir la selección extensa del caso real si se dispone del mismo volumen,
  caja y semilla. Si faltan, pedir solo esos datos; avanzar con fixtures.

**Aceptación:** reporte reproducible que distinga pertenencia, agrupación,
herencia y apariencia. No concluir “son la misma región” a partir del color.

### P1 — Asegurar separación topológica y lookup continuo (III, V)

**Trabajo**

- Extender pruebas existentes con dos regiones desconectadas de igual rango
  dentro de un dominio conectado, no con una máscara que ya las separe.
- Verificar árbol de producción frente a referencia y conectividad independiente
  en casos pequeños, incluyendo saddles de cara e interiores.
- Comprobar algoritmo 1 por punto: caminos axis-parallel ascendentes y
  descendentes, líneas constantes, límites de celda y mesetas.
- No reemplazarlo por mínimo/máximo global de los ocho vértices ni por nearest
  voxel: una celda puede cruzar múltiples zonas, incluso sin un vértice en alguna.
- Verificar búsqueda de rama por profundidad/padres y parada en saddle. Tratar
  igualdad, degeneraciones y orden crítico sin perturbar los HU mostrados.
- Preservar regiones pequeñas aunque no tengan soporte en centros nativos;
  “cero muestras nativas” no implica “volumen continuo nulo”.
- Si hay fallos, corregir en el componente de autoridad correspondiente, no con
  coloreado, máscaras o tolerancias que oculten el fallo.

**Aceptación:** puntos de igual valor en contornos distintos reciben regiones
distintas en CPU y GPU; los de un mismo contorno mantienen correspondencia.
Las discrepancias GPU no se convierten silenciosamente en la rama padre.

### P2 — Completar jerarquía y medidas conforme a III

**Trabajo**

- Auditar poda de pares saddle–extremum, colapso monótono de grado dos,
  asignación de zonas/arcos y rama raíz.
- Separar explícitamente:
  1. criterio que **construye** la descomposición;
  2. umbral que **agrupa** ramas de una descomposición existente.
- Incorporar prioridad por volumen/hipervolumen donde falte. Revisar la
  definición y actualización de medidas tras una poda en la referencia [34]
  citada por Weber; no inventar equivalencia entre suma de centros y medida
  geométrica continua.
- Documentar estimación, tolerancia y error de cada criterio. Reutilizar medidas
  nativas y cotas continuas donde proceda; resolver orden ambiguo o declararlo,
  sin afirmar una reproducción exacta de hipervolumen si se usa aproximación.
- Conservar overrides al colapsar/expandir. Para cambio de jerarquía, establecer
  remapeo explícito por regiones originales o reinicio informado del estado
  incompatible; nunca transferir estilos por coincidencia de ID numérico.
- Versionar caché si cambian semántica, criterio de construcción o payload.

**Aceptación:** fixture donde persistencia e hipervolumen producen prioridades
distintas, con el resultado esperado y reproducible. Expandir detalle recupera
regiones y ediciones; agrupar no cambia el CT ni cancela el campo.

### P3 — TF locales independientes en el renderer principal (III, VII.A)

**Trabajo**

- Completar el contrato de TF efectiva: local propia, heredada y global.
  Mostrar la rama que aporta la TF.
- Auditar el dominio HU de las curvas. Garantizar que editar la TF de A no
  desplaza accidentalmente la de B por window/level compartido. Puede usarse un
  eje HU común explícito o dominios por TF; la edición local debe ser inequívoca.
- Mantener tablas GPU indexadas por IDs discretos, sin interpolar identificadores.
  Interpolar el escalar trilinealmente y aplicar la TF **después** del lookup.
- Verificar RGB/extinción, paso físico y composición. Usar la referencia CPU
  para pruebas de material y rayos con la misma semántica.
- Verificar la optimización `nativeUniformMaterial`: al introducir una diferencia
  local debe desactivarse; no puede omitir clasificación cuando se necesita ID.
- Conservar detalles numéricos robustos y diagnósticos. Medir muestras inciertas
  y resolver los casos que afecten a las demostraciones; no ocultar magenta
  asignando una región arbitraria ni ejecutar un raycast exacto completo por
  píxel sin medir su coste.
- Incorporar restablecer/heredar y deshacer de TF con alcance explícito.

**Aceptación central:** con igual HU, A puede ser rojo/opaco y B azul/transparente.
Cambiar A mantiene el material de B si B no hereda de A. Las pruebas se ejecutan
sin resaltado, guías, banda HU ni atenuación por selección. El píxel final puede
cambiar por oclusión: verificar independencia con consultas de material, no
exigiendo que todos los píxeles de pantalla permanezcan iguales.

### P4 — Integrar selección y edición en la interacción propia (VI)

**Trabajo**

- Hacer directo el recorrido seleccionar región → ver rama → editar TF local,
  dentro de los paneles habituales. Evitar depender de descubrir una segunda
  ventana de configuración.
- Conservar pan/zoom, selección, foco, navegación por conexiones, agrupación y
  resaltado del árbol 2D.
- Vincular eje vertical del árbol con HU y editor de TF. Revisar el uso interno
  de ranks de `trilinearOrderingGraph`: ranks sirven para ordenar, no para
  etiquetar ni espaciar un eje como si fueran HU. Ofrecer detalle legible sin
  perder valores críticos próximos.
- Permitir selección de región original aunque el dibujo muestre un grupo;
  mostrar claramente qué se edita, qué se hereda y qué se seleccionó.
- Picking DVR: seguir el rayo y el umbral de visibilidad/material conforme a VI.
  Permitir elegir desde el corte una región tapada. Conservar el corte de
  referencia al navegar el árbol.
- Mantener `Regions together` como herramienta de unión; no confundir
  “usar regiones vinculadas” con “crear TF local”.
- El corte CT de referencia conserva su lectura original; ofrecer inspección
  vinculada de material/valor transformado cuando sea necesaria, claramente
  identificada. No reemplazar inadvertidamente el CT original.
- Guardar/restaurar un estado de exploración reproducible (volumen/caja,
  jerarquía, TF, agrupación, cámara y cancelaciones). Extender un mecanismo
  existente si lo hay; no fingir que el export de métricas ya guarda la escena.

**Aceptación:** un recorrido UI automatizado y uno manual pueden seleccionar A,
editar su TF, seleccionar B, editar otra TF y recuperar ambas al cambiar detalle.
Funciona desde corte y árbol; el picking del DVR concuerda en puntos visibles.

### P5 — Construir cancelaciones y tubos (IV)

**Trabajo**

- Añadir estado explícito de cancelación de pares sobre la jerarquía existente,
  distinto del filtro de dibujo y de la transparencia.
- Implementar referencia CPU antes del shader. Para máximos y mínimos, obtener
  trayectos desde el saddle por ascenso/descenso más pronunciado y dividirlos
  en tubo hijo y tubo padre, restringidos a las zonas correspondientes.
- Definir radio base mediante distancia desde el saddle a otra zona distinta
  de padre/hijo; decrecer el radio hacia el extremo como describe IV.
  Documentar discretización, métrica espacial y tolerancias: el paper no fija
  todos los detalles numéricos de esa heurística.
- No usar una segmentación anatómica como frontera de tubos.
- Manejar obstrucciones por otras zonas, fin del tubo padre insuficiente,
  escalado del hijo respecto del saddle y truncamiento/aplanamiento cuando
  el tubo hijo queda obstruido por descendientes.
- Implementar la alternativa extrema de aplanamiento cuando no exista tubo
  significativo, con un motivo observable; no denominarla cancelación suave.
- Registrar trayectoria, zona, radio y valores originales/reemplazo para poder
  contrastar con las figuras 2 y 5.

**Aceptación:** fixtures con máximos, mínimos, obstrucción de padre, obstrucción
de hijo y caso degenerado. La cancelación produce la conectividad prevista
sin crear extremos espurios en los controles analíticos; verificar con un
oráculo independiente de la propia función que genera el tubo.

### P6 — Renderizar simplificación dinámica y reversible (VII.B)

**Trabajo**

- Subir tablas por tubo, indexadas por valor: `pt(v)`, `rt(v)`, `ft(v)`.
- Implementar la mezcla del paper:

  ```text
  b = clamp(σ * (rt(v) - ||ps - pt(v)||) / rt(v), 0, 1)
  vout = (1 - b) * vin + b * ft(vin)
  ```

  Usar σ > 1 (el paper ejemplifica 2); tratar radio nulo y posiciones fuera
  del tubo sin divisiones inválidas.
- Precalcular la referencia al tubo aplicable por vóxel según el criterio de
  influencia descrito en VII.B, considerando tubo padre y tubos hijos de su
  zona. Validar la traducción a muestras continuas y fronteras entre zonas.
- Aplicar scale–bias **antes** de la mezcla y mantener las tablas de reemplazo
  en el mismo sistema de valores.
- Componer transformaciones de cancelaciones anidadas. Definir el orden:
  para aplicar `(s1,b1)` y luego `(s2,b2)`, la composición es
  `(s2*s1, s2*b1+b2)`. Recuperar estado canónico al deshacer si una operación
  no es invertible; no acumular deriva numérica con sucesivas inversas.
- Extender la referencia CPU, las consultas de material y el shader principal
  con una misma semántica de cancelación. Mantener selección/TF coherentes.
- Registrar estado y permitir comparar original/aplanamiento/tubos sin destruir
  el original. Estas comparaciones pueden ser fixtures o herramientas de
  verificación; no necesitan otro menú permanente.

**Aceptación:** comparación CPU/GPU del valor transformado y material; hijos
anidados; cancelar/deshacer restaura el estado; barrido de isovalores reproduce
la transición suave de figs. 9–10 sin presentar aplanamiento como tubos.
Medir coste añadido con el perfil visual base.

### P7 — Limpiar la interfaz y cerrar rendimiento

**Eliminar del flujo médico**

- Checkbox y ruta **3D graph**, cámara y estado exclusivos de esa vista.
  Mantener gráfico 2D y DVR 3D. Revisar referencias antes de borrar utilidades
  compartidas con `Teaching surfaces` u otros modos.
- Botón/popup **DVR quality...**.
- Opciones `Detailed lighting (slower)`, `Local volumetric shadows (slower)`,
  `Ambient occlusion (slower)` y `Fine sampling (slower)` de la UI médica.
- Ramas de código exclusivas que queden realmente sin consumidores tras esa
  retirada, con sus tests obsoletos; no eliminar pruebas de corrección del DVR.

**Conservar y ajustar**

- Perfil visual base capturado en P0, controles de TF, window/level, opacidad,
  corte y cámara del volumen.
- Muestreo de referencia configurable en tests/headless cuando sea necesario.
  Eliminar un control “slower” no justifica inutilizar la verificación de TF
  estrechas ni afirmar equivalencia visual a figuras sobremuestreadas.
- `Show graph`, foco/reset 2D, selección vinculada y navegación.
- Otros algoritmos y funciones del usuario no incluidos en esta eliminación.
  No sustituir merge/split por contour ni atribuirles fidelidad completa a Weber.
- Evitar nuevas mejoras cosméticas de iluminación como dependencia del proyecto.

**Rendimiento:** medir construcción fría/caliente, RAM/VRAM, frame time
mediano/p95, latencia de picking y edición, incertidumbre y cancelaciones.
Registrar resolución, GPU, volumen y paso. Fijar en P0 un presupuesto concreto
para el hardware objetivo y evaluar cambios contra él; no inventar FPS a partir
del paper ni hacer aprobar solo datasets diminutos.

**Aceptación:** calidad base preservada en escenas comparables; UI retirada,
árbol 2D intacto, TF locales interactivas y ninguna degradación silenciosa del
campo/árbol para aparentar mayor velocidad.

### P8 — Demostrar resultados y cerrar trazabilidad (VIII)

- Ejecutar los casos de la sección siguiente y conservar evidencia automatizada
  y visual.
- Buscar `fuel` y `nucleon` originales de fuentes verificables. Registrar origen,
  licencia, dimensiones, orden de bytes y hash. No añadir datasets grandes al
  repositorio ni hacer descargas dependencias de las pruebas unitarias.
- Reproducir conceptualmente figs. 7–10: contexto transparente, regiones internas
  con TF propias, y comparación de simplificación.
- Si está disponible el chest CT del paper, intentar fig. 11; si no, documentar
  la ausencia y usar un CT equivalente para validar el mecanismo, sin llamarlo
  reproducción del mismo caso.
- En el caso real del usuario, mostrar pares de puntos y explicar dónde se
  conserva o se pierde separación. Si pertenecen al mismo contorno, demostrarlo
  con conectividad/lookup, no con el tamaño de la selección.
- Actualizar las guías de uso y documentación de etapas pendientes. Conservar
  límites que sigan vigentes y retirar solo afirmaciones superadas con evidencia.

**Aceptación:** informe final con requisitos del paper, implementación, pruebas,
capturas, rendimiento y limitaciones restantes. Si falta VII.B o una prueba
esencial, la entrega es parcial, aunque la separación de TF ya funcione.

## 6. Matriz mínima de verificación

Reutilizar fixtures y tests existentes antes de añadir otros. Cada nueva prueba
debe discriminar un fallo real, no repetir la implementación.

| Caso | Qué demuestra | Evidencia exigida |
|---|---|---|
| Dos picos/cuencas con rangos iguales | Separación espacial a igual valor | Regiones distintas y TF independientes |
| Región interior y envolvente con rango solapado | Revelar interior sin apagarlo junto al exterior | Materiales + rayos + captura sin selección |
| Dos puntos del mismo contorno | Control negativo de falsa separación | Misma región al nivel elegido |
| Celda con saddle de cara/interior | Algoritmo 1 y lookup continuo | Referencia independiente, CPU/GPU |
| Zona sin vértice nativo interior | Evitar pérdida por nearest voxel/soporte cero | Muestras continuas correctamente clasificadas |
| Meseta, igualdad con saddle, borde del dominio | Degeneraciones y coordenadas | Resultado determinista; sin huecos inventados |
| Agrupar/expandir padre e hijos con overrides | Herencia y recuperación | TF propias conservadas y fuente efectiva correcta |
| Prioridades distintas persistencia/hipervolumen | Construcción real de jerarquía | Orden y ramas esperadas, no solo filtro distinto |
| Cancelación de máximo y mínimo | IV | Cambio de conectividad esperado |
| Tubos obstruidos/cancelaciones anidadas | VII.B | Escalado, mezcla y undo verificables |
| CT real con A/B de HU similares | Integración en uso real | Coordenadas, región, TF y capturas reproducibles |
| CT a escala de trabajo del usuario | Viabilidad | Métricas de carga, memoria e interacción |

Las anotaciones LiTS pueden servir de referencia visual; **no constituyen el
oráculo de conectividad del campo trilineal**. Pureza/Dice no sustituyen las
pruebas de independencia de TF y pertenencia topológica.

Weber muestra separación de interfaces pulmón–aire y piel–aire, y partes de
costillas de alta densidad aisladas de columna/esternón (VIII, pp. 10–11).
El propio paper aclara que no captura costillas completas. No convertir esos
resultados en una promesa universal de separación tumor–hígado.

## 7. Archivos y pruebas de entrada para los agentes

| Unidad | Entradas principales |
|---|---|
| Árbol y pertenencia | `TrilinearField.cpp`, `TrilinearProductionTree.cpp`, `TrilinearProductionSample.cpp`, `TrilinearCellKernel.cpp` |
| Jerarquía y medidas | `ContourBranches.cpp`, `TrilinearExploration.cpp`, `TrilinearContinuousMeasures.cpp`, `TrilinearNativeMeasures.*` |
| TF y CPU | `include/topology/graphics/BranchTransfer.hpp`, `TransferFunction.hpp`, `src/medical/TrilinearRay.cpp` |
| GPU | `src/graphics/VolumeRenderer.cpp`, `VolumeTrilinear.cpp`, `shaders/volume.frag` |
| UI | `src/app/MedicalView.cpp`, `MedicalBranches.cpp`, `MedicalRegions.cpp`, `MedicalTrilinear.cpp`, `MedicalDisplay.cpp`, `include/topology/app/MedicalView.hpp` |
| Verificación | `tests/TrilinearGpuTests.hpp`, `TrilinearRayTests.cpp`, `TrilinearExplorationTests.cpp`, `TransferRenderingTests.cpp`, `RegionRenderingTests.cpp`, `MedicalUiTests.cpp` |
| Registro de tests | `CMakeLists.txt` |
| Documentación a reconciliar | `docs/weber-trilinear-model.md`, `docs/trilinear-gpu.md`, `docs/trilinear-production-tree.md`, `docs/medical-region-selection.md` |

Salvo rutas explícitas, los archivos de árbol/medidas están en `src/medical/`.
Los nombres de componentes nuevos para tubos deben seguir las convenciones
existentes; no se prescribe crear archivos vacíos ni scaffolding anticipado.

### Comandos de comprobación

Verificar opciones y tests del checkout antes de ejecutar. Estos comandos se
basan en los nombres registrados actualmente:

```sh
cmake -S . -B build -DBUILD_TESTING=ON -DTOPOLOGY_TEST_GPU=ON
cmake --build build -j 3
ctest --test-dir build -N
ctest --test-dir build --output-on-failure \
  -R '^(trilinear_field_invariants|trilinear_global_level_components|trilinear_production_tree|trilinear_branch_exploration|trilinear_ray_reference|branch_invariants|transfer_function_invariants)$'
prime-run ctest --test-dir build --output-on-failure \
  -R '^(transfer_rendering|region_rendering|trilinear_viewer_smoke)$'
```

`prime-run` corresponde al entorno NVIDIA del usuario; documentar el comando
equivalente si el agente trabaja en otra GPU. Sin contexto gráfico, las pruebas
GPU quedan pendientes, no aprobadas. Añadir los nuevos tests de tubos y
reproducción a CTest; no inventar sus nombres en reportes antes de registrarlos.

## 8. Instrucciones de ejecución y entrega entre agentes

1. Leer este plan y las secciones del PDF asignadas. Explorar símbolos actuales
   con CodeGraph y revisar cambios del usuario antes de editar.
2. Empezar por P0. Cada fase entrega código reutilizado/corregido, pruebas y un
   registro breve de evidencia; no hacer un refactor masivo previo.
3. No trabajar simultáneamente sobre el shader, `MedicalView` o el contrato TF
   sin un responsable de integración. Dependencias matemáticas antes de UI.
4. Las fases pueden subdividirse en unidades revisables; cada unidad debe dejar
   compilación y pruebas coherentes. No declarar implementado un algoritmo
   solamente porque hay controles visibles.
5. Guardar evidencia en `docs/validation/weber/` o en el mecanismo equivalente
   existente: configuración/semillas, comandos, resultados, capturas pequeñas y
   referencia a artefactos pesados fuera del repositorio.
6. El PDF local no estaba versionado al crear este plan. No incorporarlo ni
   modificarlo automáticamente. Si falta en otro checkout, obtener la fuente
   primaria antes de implementar sus detalles.

Plantilla de entrega por unidad:

```text
Fase / requisito del paper:
Código reutilizado:
Cambio realizado:
Caso que antes fallaba o capacidad ahora demostrada:
Comandos y resultados:
Evidencia visual/material/topológica:
Limitaciones y dependencia siguiente:
```

### Seguimiento verificado — no repetir unidades terminadas

Checks añadidos a petición del usuario. Un check acredita la unidad indicada,
no toda la fase ni todos los volúmenes posibles. Evidencia y límites:
`docs/validation/weber/status.txt`.

- [x] **P0:** baseline, diagnóstico consultable por posición, parámetros y
  captura sintética A/B con coordenadas y hashes (`43f0212`, `bcd219d`).
- [ ] **P0:** reproducir el caso real de la rama 325774 con volumen/caja/semillas.
- [x] **P1:** corpus CPU/GPU y controles independientes para igual HU,
  saddles de cara/interiores y zona sin vértices; certificación fraccionaria
  corregida (`82c210c`, `continuous-zones.txt`).
- [x] **P2:** construcción por costes direccionales y prioridades divergentes
  persistencia/volumen/hipervolumen; conservación al agrupar y reinicio
  informado al reconstruir (`19fa6a3`, `fca4d04`).
  Son estimadores de soporte/Riemann, sin cota de error geométrico continuo;
  empates/orden ambiguo declarados en `geometric-hierarchy.txt`.
- [x] **P3:** dominios locales independientes, herencia, reset/undo,
  material/rayos y reproducción visual sin selección (`8507b17`, `50b7571`).
- [x] **P4:** editor integrado en el explorador regional, identidad original
  separada de unión/selección y CT original gris (`f409355`, `f985ec6`).
- [x] **P4:** editor con selección/grupo/fuente efectiva distinguibles, color
  uniforme y transparencia local con undo; árbol coloreado por TF sin sustituir
  el color por resaltado; comparación efectiva/guardada en el rango HU del
  árbol (`8e1f181`). Ver `intuitive-local-tf.txt` y tests UI reales de estados agrupados.
- [x] **P4:** navegación desde árbol conserva el corte CT; editor de 340 px
  ensayado en ventanas de 1000×760 y 1440×960; reinicio de estilos confirmado
  explícitamente antes de reconstruir. Esto no sustituye el recorrido humano.
- [ ] **P4:** guardar/restaurar escena completa; recorrido humano y picking
  clínico concordante desde CT/árbol/DVR.
- [ ] **P5:** referencia CPU de cancelaciones, trayectos, radios, obstáculos,
  escalado y alternativa de aplanamiento con oráculos de conectividad.
  - [x] Correspondencia física de anchors nativos y eventos aislados de cara/
    cuerpo, sin interpretar widgets como coordenadas; ambigüedad/degeneración
    explícitas (`saddle-locations.txt`).
  - [x] Construcción automática de tubos en controles 3D de máximos/mínimos:
    caminos físicos monótonos, radios con obstáculos de zonas continuas,
    comprobación de intervalos interpolados, escalado respecto del saddle si
    falta altura en el padre y tablas pt/rt/ft generadas. Barrido independiente
    de componentes/extremos en malla y 66 comparaciones CPU/GPU adicionales
    (`generated-cancellation.txt`). No acredita todos los casos de IV.
  - [ ] Truncamiento por obstrucción del hijo, degeneraciones restantes,
    conectividad de composición geométrica anidada y aceptación general.
- [ ] **P6:** tablas de tubos, tubo aplicable, scale–bias, mezcla CPU/GPU,
  composición anidada, reversión canónica y coste medido.
  - [x] Núcleo numérico para **tablas suministradas**, no generadas: pt/rt/ft,
    mayor influencia dentro de zona original, scale–bias antes de mezcla,
    composición anidada y undo canónico, incluidos estados no invertibles.
    Material/rayos CPU y shader principal comparten semántica; 210 acuerdos
    CPU/GPU y CT original preservado (`cancellation-reference.txt`,
    `cancellation-gpu.txt`; commits `9743cf7`, `3b4013e`).
    Esto NO acredita generación geométrica ni toda P6.
  - [ ] Completar generación automática P5, aceleración de tubo aplicable por vóxel,
    integración de cancelación completa en UI y coste a escala de trabajo.
- [x] **P7:** retirar 3D graph y DVR quality del flujo médico conservando
  perfil base, árbol 2D y otros algoritmos (`a863ee5`).
- [ ] **P7:** presupuesto y mediciones de rendimiento/memoria a escala clínica.
- [x] **P8:** capturas reales del visualizador y manifiesto reproducible para
  separación sintética A/B (`bcd219d`, `captures.txt`).
- [ ] **P8:** datasets originales verificados, comparación de simplificación,
  caso CT real, reconciliación de guías e informe final completo.

### Cierre global

- [x] A/B con HU iguales reciben TF independientes en la aplicación principal.
- [x] La separación procede del campo/árbol, no de labels ni máscaras auxiliares.
- [x] Clasificación continua correcta en el corpus verificado, incluidos saddles
  y zonas sin vértices; incertidumbres GPU restantes siguen explícitas.
- [x] Jerarquía por criterios documentada y verificada, incluido hipervolumen
  estimado de Riemann (no integración continua exacta).
- [ ] Selección y edición funcionan desde CT, árbol 2D y DVR.
- [ ] Agrupación, herencia, selección y cancelación tienen semánticas distintas.
- [ ] IV y VII.B implementadas: tubos, obstáculos, scale–bias, mezcla y reversión.
- [ ] CT original preservado y valor transformado identificado.
- [x] `3D graph` y controles DVR lentos retirados; calidad base conservada.
- [ ] Resultados de separación y simplificación reproducibles, con evidencia real.
- [ ] Rendimiento medido a escala de trabajo; incertidumbre no ocultada.
- [ ] Guías actualizadas y ninguna afirmación de “Weber completo” sin trazabilidad.
