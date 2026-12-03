SUBDIRLIST(SUBDIRS ${CMAKE_CURRENT_SOURCE_DIR})

ADD_SUBDIRECTORY(extra_src)

if(SPHINXSYS_2D AND SPHINXSYS_BUILD_2D_EXAMPLES)
    ADD_SUBDIRECTORY(2d_examples)
endif()

if(SPHINXSYS_3D AND SPHINXSYS_BUILD_3D_EXAMPLES)
    ADD_SUBDIRECTORY(3d_examples)
endif()

# Isolated TEAM7 A-phi CK stack (electromagnetic_dynamics). Does not feed Ophelie EM.
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/team7_aphi_ck/CMakeLists.txt)
    ADD_SUBDIRECTORY(team7_aphi_ck)
endif()
