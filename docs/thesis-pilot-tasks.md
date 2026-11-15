# Comprobar la utilidad del control topológico en CT

**Primero comprobar la selección; después comparar su utilidad.** Este piloto
evalúa si la topología permite controlar selectivamente el DVR dentro de una
visualización híbrida. No pretende identificar tejidos automáticamente ni validar
diagnósticos. La propuesta debe acordarse con la asesora antes del experimento.

**La instrumentación T3–T5 ya está implementada.** Para ejecutar el análisis,
seguir la [guía completa de uso](medical-study-workflow.md); las tareas de abajo
separan desarrollo disponible de trabajo experimental que debes realizar.

## Pregunta y resultado esperado

> ¿La selección por ramas permite explorar una lesión y su entorno de forma más
> selectiva que un intervalo HU y una componente espacial conectada?

Comparar las tres selecciones con el mismo dominio, semilla e información inicial.
Después comparar el híbrido con TF global frente al mismo híbrido con TF locales.
La segmentación se usa para evaluar; cualquier uso para localizar la lesión o
definir la caja debe declararse como asistencia, no descubrimiento autónomo.

El resultado puede ser positivo, condicionado a ciertos casos o negativo. Una
selección que no supera la componente conexa no justifica por sí sola añadir una
jerarquía más compleja.

## Tareas en orden

| ID | Tarea | Entregable y criterio de aceptación |
|---|---|---|
| T0 | Acordar alcance con la asesora | Una pregunta, una tarea visual y una definición de éxito. No prometer segmentación ni utilidad clínica. |
| T1 | Verificar la cadena de selección con datos sintéticos | Dos regiones de HU solapados topológicamente separables y un caso negativo conectado sin separación útil. Comprobar campo → propietario → rama → representante → selección → material. Mismos resultados antes/después de cargar caché. |
| T2 | Selección regional implementada; evaluar su uso | Rama propia, grupo visible capturado, subárbol y unión explícita, con pruebas CPU/GPU y conteo deduplicado. La evaluación/exportación está separada en **Analyze...** (T4). |
| T3 | Comparadores disponibles; elegir intervalos según protocolo | **Analyze...** ofrece intervalo HU global y componente 6-conexa desde semilla, sin etiquetas. Captura parámetros aplicados. |
| T4 | Evaluación 3D disponible; elegir la referencia del ensayo | **Build 3D reference from seed** usa una componente de etiqueta del CT original. Evaluar/capturar cobertura, pureza, Dice y fuga; se conserva denominador de lesión completa si hay recorte. Las guías de navegación siguen siendo 2D. |
| T5 | Casos/exportación disponibles; registrar los ensayos | **Case... / --ct-case**, filas de sesión y export CSV/JSON con parámetros, selección RLE y huella de datos. Exportar antes de cerrar. |
| T6 | Ejecutar piloto de 3–5 lesiones | Incluir distintos contrastes/tamaños sin elegir solo ejemplos favorables. Comparar fuga al entorno a cobertura semejante, o cobertura a fuga semejante. Guardar fracasos y ajustes realizados. |
| T7 | Evaluar tarea visual en el híbrido | Mantener iguales superficies, cámara inicial y calidad. Registrar éxito según criterio acordado, ajustes y tiempo; separar correspondencia geométrica de facilidad de exploración. |
| T8 | Decidir siguiente etapa | Si hay ventaja, ampliar casos y evaluación. Si depende de parámetros, estudiar estabilidad. Si no supera el comparador sencillo, revisar campo, representación o pregunta con la asesora. |

T2–T5 tienen implementación y pruebas técnicas; no demuestran utilidad anatómica.
T1 tiene comprobaciones sintéticas de pertenencia/renderizado y un control negativo
de campo constante con etiquetas distintas: no hay separación topológica útil.
Falta acordar el criterio científico del piloto. Puedes comenzar T6 con la
instrumentación disponible. T7 requiere una tarea visual y criterio de éxito
acordados; la herramienta registra tiempo opcional y ediciones de selección.
T0 y la evaluación científica siguen pendientes.

### Métricas mínimas

Para selección `S` y lesión de referencia `L`, dentro del dominio declarado:

- Cobertura: `|S ∩ L| / |L|`.
- Pureza: `|S ∩ L| / |S|`.
- Dice: `2 |S ∩ L| / (|S| + |L|)`.
- Tejido externo: `|S \ L|`, reportado como muestras y estimación física.

Una selección vacía tiene cobertura/Dice cero si la lesión no está vacía, y
pureza no definida. Si la ROI corta la lesión, registrar la cobertura de la lesión
original y no presentar la intersección recortada como recuperación completa.
No llamar volumen continuo exacto al conteo de muestras por volumen de vóxel.

La mejor unión elegida con conocimiento de la etiqueta es un análisis oráculo de
capacidad de representación, no un procedimiento interactivo o automático validado.

## Interacción implementada: comenzar por el CT, no por los nodos

**Flujo adicional implementado, sin eliminar el modo individual.** Ver los
[pasos de uso](medical-region-selection.md). El grafo puede ocultarse para ampliar
el CT y mostrarse de nuevo como explicación de la selección.

1. Marcar una semilla o una caja en cortes CT; mantener el corte de referencia.
2. Pulsar **Explorar esta región**: listar y previsualizar los conjuntos que la
   intersectan. Seleccionar todos los candidatos enlazados como una unión explícita,
   sin obligar a recorrerlos uno por uno. No llamarla selección automática del tumor.
3. Ofrecer alcances explícitos: **Rama propia**, **Grupo actual**, **Subárbol** y
   **Unión manual**. Se muestran muestras únicas; la estimación física y métricas
   anatómicas exportables están en **Analyze...** (T4).
4. Permitir añadir/quitar regiones y deshacer. Para ampliar por jerarquía usar
   **Include descendants**; para ampliar espacialmente ajustar el rango k de la
   caja. Un control de expansión física en mm queda para trabajo futuro.
   Cercanía en el grafo no significa cercanía anatómica.
5. Separar **detalle del grafo** de **selección** y de **apariencia**. Cambiar el
   detalle no debe cambiar silenciosamente la selección guardada; identificarla
   mediante IDs originales y mostrar qué agrupaciones visibles la contienen.
6. Aplicar **Focus + context** o **Isolate selection** al conjunto indicado.
   Las TF locales siguen en el modo individual, con su herencia existente;
   no se implementa edición de TF sobre una unión arbitraria en esta entrega.
7. En **Analyze...**, alternar HU global / HU conectado / restaurar unión regional,
   evaluar y capturar resultados sin depender de los píxeles del DVR.

En Mapper, una unión puede tener muestras compartidas: deduplicarlas. No llamar
“ramas de contour tree” a nodos Mapper. El filtro de tamaño del dibujo no debe
descartar miembros de una selección analítica.

### Variación fina no equivale automáticamente a ruido

Una apariencia de sal y pimienta puede mezclar heterogeneidad anatómica,
textura, volumen parcial y ruido de adquisición/reconstrucción. No es posible
atribuir su origen solo por verla. Tampoco baja persistencia significa
irrelevancia clínica.

Conservar HU y resolución originales como referencia. Primero agrupar para la
exploración sin alterar el campo. Si se estudia filtrado, hacerlo como variante
explícita con escala física registrada y resultados comparados; no como limpieza
silenciosa ni forma de conseguir un resultado favorable.

## Infraestructura ya implementada

- [x] Caché persistente de Mapper, merge/split, preview de bandas y contour PL,
  incluyendo pertenencias, datos de consulta PL y jerarquía de ramas.
- [x] Conservar la caché exacta trilineal existente.
- [x] Estado y reconstrucción forzada en **Domain / ROI... → Cache**.
- [x] Pruebas de reutilización, invalidación y recuperación de corrupción.
- [x] Flujo conjunto desde semilla/rectángulo/caja con rango k, manteniendo
  selección individual y sin suavizado.
- [x] Unión estable, adición/sustracción, descendientes y deshacer una operación.
- [x] Pruebas CPU/GPU y de UI en los seis modos sobre datos sintéticos.
- [x] Comparadores HU global y HU + conectividad, evaluación de referencia 3D,
  selección de caso y exportación CSV/JSON de sesiones.

Ver [uso y límites de la caché](medical-topology-cache.md). La caché no demuestra
utilidad anatómica ni sustituye las tareas del piloto.
