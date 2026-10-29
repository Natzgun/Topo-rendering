# Trabajo futuro: topología trilineal del CT

La prioridad es cerrar la validación y el rendimiento sobre el CT completo.
Las pruebas pequeñas del constructor y del visor no sustituyen esa aceptación.

## Pendientes prioritarios

- [ ] **Validar el CT completo:** comprobar el árbol, los propietarios espaciales,
  las ramas y las medidas sobre todos los datos, conservando HU, coordenadas y
  etiquetas originales, sin recortes ni reducción de resolución.
- [ ] **Medir y optimizar el rendimiento:** registrar tiempo de preparación,
  memoria máxima CPU/GPU, FPS y latencia de selección en el sistema completo.
- [ ] **Reducir la incertidumbre GPU:** resolver más casos críticos y degenerados
  que actualmente aparecen en magenta. Mantener la CPU exacta como referencia y
  comprobar la concordancia CPU/GPU, sin asignar ramas por aproximación.
- [ ] **Guardar el árbol en disco:** reutilizar el resultado al abrir el mismo CT,
  verificando su correspondencia con los datos y la versión del formato para no
  cargar resultados obsoletos.

## Extensión opcional: etapa 6

- [ ] Implementar la simplificación reversible de Weber mediante tubos de
  cancelación, inversión del gradiente y escala/sesgo. Mantener el campo modificado
  separado de los HU originales y permitir deshacer las operaciones.

Esta extensión no es un requisito para cerrar la integración de la etapa 5.

## Referencias

- [Constructor y exploración de ramas](trilinear-production-tree.md).
- [Renderizado GPU y selección enlazada](trilinear-gpu.md).
- [Referencia CPU de clasificación y rayos](trilinear-ray-reference.md).
