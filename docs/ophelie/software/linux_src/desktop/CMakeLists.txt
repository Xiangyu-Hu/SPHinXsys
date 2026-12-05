cmake_minimum_required(VERSION 3.21)
project(ophelie_desktop LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)
set(CMAKE_AUTOUIC ON)

# Ubuntu 24.04 system VTK 9.1 is built against Qt5 (VTK_QT_VERSION=5).
find_package(MPI REQUIRED COMPONENTS C CXX)
find_package(Qt5 REQUIRED COMPONENTS Widgets OpenGL)
find_package(VTK REQUIRED COMPONENTS
  CommonCore
  CommonDataModel
  CommonColor
  FiltersCore
  FiltersSources
  IOGeometry
  IOXML
  InteractionStyle
  InteractionWidgets
  RenderingAnnotation
  RenderingCore
  RenderingOpenGL2
  GUISupportQt
)

add_executable(ophelie_desktop
  src/main.cpp
  src/AuthStore.cpp
  src/AuthStore.h
  src/MainWindow.cpp
  src/MainWindow.h
  src/MonitorPlotWidget.cpp
  src/MonitorPlotWidget.h
  src/PasswordDialog.cpp
  src/PasswordDialog.h
  src/ProjectModel.cpp
  src/ProjectModel.h
  src/SecondaryDevDialog.cpp
  src/SecondaryDevDialog.h
  src/SolverProcess.cpp
  src/SolverProcess.h
  src/SplashDialog.cpp
  src/SplashDialog.h
  src/VtkViewWidget.cpp
  src/VtkViewWidget.h
  resources/ophelie.qrc
)

target_include_directories(ophelie_desktop PRIVATE src)
target_link_libraries(ophelie_desktop PRIVATE
  Qt5::Widgets
  Qt5::OpenGL
  MPI::MPI_C
  ${VTK_LIBRARIES}
)

vtk_module_autoinit(
  TARGETS ophelie_desktop
  MODULES ${VTK_LIBRARIES}
)

install(TARGETS ophelie_desktop RUNTIME DESTINATION bin)
