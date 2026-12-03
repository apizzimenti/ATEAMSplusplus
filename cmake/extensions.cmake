
################################################################################
## Enables native thread pool extensions for BS::thread_pool.                 ##
################################################################################

if(mimalloc)
	# For the main library build, enable mimalloc.
	list(APPEND SOURCE_HEADERS
		${PROJECT_SOURCE_DIR}/include/ATEAMS++/enable_native_extensions.h
	)
endif()
