project(test_io_environment)

add_executable(${PROJECT_NAME} test_io_environment.cpp)
target_link_libraries(${PROJECT_NAME} sphinxsys_3d GTest::gtest GTest::gtest_main)

include(GoogleTest)
gtest_discover_tests(${PROJECT_NAME})
