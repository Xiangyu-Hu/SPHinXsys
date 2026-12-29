
if(SPHINXSYS_2D)
	ADD_SUBDIRECTORY(for_2D_build)
endif()

if(SPHINXSYS_3D)
	ADD_SUBDIRECTORY(shared)
	ADD_SUBDIRECTORY(for_3D_build)
endif()
