# El módulo FindEigen3 de VTK no lee la versión de Eigen 5 (la define en Eigen/Version).
# Se busca Eigen3 solo en modo configuración; los demás paquetes no cambian.
macro(find_package name)
  if("${name}" STREQUAL "Eigen3")
    _find_package(Eigen3 CONFIG REQUIRED)
  else()
    _find_package(${ARGV})
  endif()
endmacro()
