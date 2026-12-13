cmake_minimum_required(VERSION 3.21)
project(ophelie_desktop_qt LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)
set(CMAKE_AUTOUIC ON)

# Prefer Qt6; allow Qt5 if only that is available.
find_package(Qt6 QUIET COMPONENTS Widgets OpenGLWidgets)
if(Qt6_FOUND)
  set(OPHELIE_QT_PACKAGE Qt6)
else()
  find_package(Qt5 REQUIRED COMPONENTS Widgets)
  set(OPHELIE_QT_PACKAGE Qt5)
endif()

# VTK with GUISupportQt (and preferably RenderingOpenGL2, IOXML, IOGeometry)
find_package(VTK REQUIRED COMPONENTS
  CommonCore
  CommonDataModel
  FiltersSources
  FiltersCore
  InteractionStyle
  InteractionWidgets
  RenderingCore
  RenderingOpenGL2
  RenderingAnnotation
  RenderingUI
  IOXML
  IOGeometry
  GUISupportQt
)

add_executable(ophelie_desktop_qt
  src/main.cpp
  src/MainWindow.cpp
  src/MainWindow.h
  src/VtkViewWidget.cpp
  src/VtkViewWidget.h
  src/ParamPanel.cpp
  src/ParamPanel.h
  src/MonitorPlotWidget.cpp
  src/MonitorPlotWidget.h
  src/SolverProcess.cpp
  src/SolverProcess.h
  src/CaseProject.cpp
  src/CaseProject.h
  src/SecondaryDevDialog.cpp
  src/SecondaryDevDialog.h
  resources/ophelie_desktop.qrc
)

target_include_directories(ophelie_desktop_qt PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

if(Qt6_FOUND)
  target_link_libraries(ophelie_desktop_qt PRIVATE Qt6::Widgets Qt6::OpenGLWidgets ${VTK_LIBRARIES})
else()
  target_link_libraries(ophelie_desktop_qt PRIVATE Qt5::Widgets ${VTK_LIBRARIES})
endif()

vtk_module_autoinit(
  TARGETS ophelie_desktop_qt
  MODULES ${VTK_LIBRARIES}
)

install(TARGETS ophelie_desktop_qt RUNTIME DESTINATION bin)
