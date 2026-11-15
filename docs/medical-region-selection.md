# Explorar desde una región del CT

**Marcar una región propone candidatos; no detecta un tumor.** El nuevo flujo
**Regions together** permite seleccionarlos conjuntamente sin recorrer cada nodo.
**One element**, los clics en el grafo y el picking individual siguen disponibles.
No se aplica suavizado ni se eliminan características del campo.

## Pasos de uso

1. Cargar el CT, ajustar el dominio y calcular el algoritmo.
2. En **ANALYSIS → Explore...**, elegir **Regions together** (predeterminado).
   Cerrar el explorador para interactuar con el CT.
3. Hacer clic izquierdo sobre una muestra CT para marcar una semilla, o
   **Shift + arrastrar** para marcar un rectángulo. El explorador se abre.
   **Ctrl + clic** sobre una guía visible conserva el enlace a su componente
   etiquetada 2D como alternativa asistida.
4. Para una caja 3D, ajustar el rango **k** del explorador. Los extremos son
   inclusivos y se expresan en índices del recorte actual, no en mm ni en
   índices originales. Se usa el mismo rectángulo x/y en esos cortes.
   Una guía sigue siendo 2D; **Use rectangular box instead** convierte su
   rectángulo envolvente a caja y puede incluir tejidos no etiquetados.
5. Elegir el alcance de la siguiente operación y pulsar **Use linked regions**.
   Se reemplaza la selección por la unión de candidatos. **Add linked** y
   **Remove linked** permiten refinarla con nuevas semillas/cajas.
6. Las casillas de candidatos añaden o quitan regiones con el alcance elegido.
   La lista **Selected original regions** permite quitar solo una región original.
   **Undo last region edit** deshace una operación.
7. Pulsar **Focus + context** para atenuar el entorno o **Isolate selection**.
   En **Selection...** siguen disponibles controles de contexto/revelado.
   El corte CT no se atenúa ni se desplaza por estas operaciones; conserva
   resaltados y guías de referencia. Una TF transparente puede ocultar parte
   de una selección; seleccionar no garantiza visibilidad.
8. Desactivar **DISPLAY → Show graph** para ampliar el espacio del CT. Volver
   a activarlo no cambia la selección, ni recalcula la topología.

Para marcar otra semilla/caja, cerrar el popup con Escape (puede requerir salir
primero de la lista enfocada). La selección anterior permanece mientras se
identifican los nuevos candidatos; no se reemplaza hasta confirmar una operación.

## Alcances explícitos

| Alcance | Significado |
|---|---|
| Own branches | Solo los IDs de ramas originales indicados |
| Current display groups | Captura los miembros de los grupos visibles actuales |
| Subtrees | Ramas indicadas y todos sus descendientes |

Estos alcances jerárquicos se ofrecen solo en PL/trilineal. Los otros algoritmos
usan uniones de sus propias pertenencias nativas, sin inventarles una jerarquía
contour. En Mapper los miembros compartidos se cuentan una sola vez.
**Include descendants** amplía explícitamente una selección contour ya creada.

La selección guarda una máscara de IDs originales. Cambiar persistencia,
criterio de detalle o mínimo de vóxeles del dibujo **no cambia sus miembros**.
La agrupación visible puede contener solo una parte seleccionada; el resaltado
del grafo no significa que todo el grupo esté incluido.

Los candidatos del flujo conjunto incluyen detalle oculto por el dibujo. El
contador del explorador muestra IDs originales y muestras nativas únicas; no es
un volumen continuo exacto ni una métrica de correspondencia anatómica.

## Conservar la exploración individual

**One element** mantiene la lista y navegación anteriores. Seleccionar un nodo,
una rama o un resultado individual reemplaza la unión activa por esa selección.
En contour, el picking individual continúa usando los representantes visibles;
las operaciones conjuntas usan los IDs originales guardados.

Las TF locales y su herencia siguen en **Branch details / local TF** del modo
individual. La selección conjunta no modifica esos materiales ni hace pasar
la herencia de apariencia por pertenencia a la selección. La representación
topológica permanece activa mientras exista una unión de ramas no vacía.

Guías y mallas son referencias independientes: no se ocultan automáticamente
al aislar el DVR. Si tapan la región, ajustar su visibilidad/opacidad por separado.

## Verificación y límites

- `region_selection_invariants`: unión, grupos, subárboles, adición/sustracción,
  deshacer, IDs inválidos y recorrido de una caja 3D.
- `trilinear_ray_reference`: paridad de máscara original y fallback CPU.
- `region_rendering`: selección PL/trilineal por IDs originales en GPU, antes
  y después de agrupar, y consulta de foco.
- `trilinear_viewer_smoke`: gestos/listas individuales conservados y semilla CT,
  checkbox regional, unión, filtros, descendientes, deshacer y ocultación del grafo
  en los seis modos, sobre fixtures sintéticos.

No se ha validado eficacia anatómica, rendimiento en cajas grandes ni utilidad
clínica. Las ediciones pueden recorrer todas las pertenencias/muestras de la ROI;
usar un dominio local para comenzar. Cambiar dominio/algoritmo o recalcular
reinicia la selección: sus IDs pertenecen al resultado topológico actual.

Ver [tareas del piloto](thesis-pilot-tasks.md) para los siguientes pasos.

### Reproducir las comprobaciones

```sh
cmake -S . -B build
cmake --build build --target region_selection_tests region_rendering_tests \
  trilinear_ray_tests topology_lab medical_ui_tests -j 3
prime-run ctest --test-dir build --output-on-failure \
  -R '^(region_selection_invariants|region_rendering|trilinear_ray_reference|trilinear_viewer_smoke)$'
```

Los tests gráficos requieren `TOPOLOGY_TEST_GPU=ON`; `prime-run` corresponde a la
configuración de GPU híbrida de esta máquina. Se comprobaron también las
regresiones de renderizado híbrido/TF, guías, cachés, contour, ramas y ROI.
Resultado de esta entrega: **13/13 pruebas aprobadas**, incluyendo el explorador
abierto al redimensionar entre 1000×760 y 1440×960. Son pruebas funcionales con
datos sintéticos, no una evaluación anatómica sobre LiTS.

Unidades de cambio: modelo puro `RegionSelection.hpp` con sus pruebas; máscara
de ramas GPU/fallback CPU con sus pruebas; integración de interacción/documentación
con regresiones UI. Para retirar este flujo, quitar `MedicalRegions.cpp` y sus
entradas CMake/estado/llamadas UI, después el buffer/uniforme de selección múltiple
y el parámetro de máscara del fallback. Mantener el flujo individual y la caché.
No descartar cambios previos ajenos en los archivos compartidos.
