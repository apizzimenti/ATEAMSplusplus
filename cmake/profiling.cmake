################################################################################
## Profile configurations.                                                    ##
################################################################################


list(APPEND ARITHMETIC.PROFILING
	"addition"
)

list(APPEND MODELS.PROFILING
	# "Bernoulli"
	# "InvadedCluster"
	# "Invasion"
	"SwendsenWang"
	# "Glauber"
)

list(APPEND TOPOLOGY.PROFILING
	"persistence"
)

list(APPEND PROFILING.CONFIG
	"Cubical"
)

if (PROFILE)
	# Create the samples.
	if(PROFILE_CONFIG)
		foreach(COMPLEX IN LISTS PROFILING.CONFIG)
			add_executable(profiling.config.${COMPLEX} performance/config/${COMPLEX}.cpp)
			target_link_libraries(profiling.config.${COMPLEX} PUBLIC ATEAMS++)
			target_compile_options(profiling.config.${COMPLEX} PUBLIC "${PROFILE_COMPILE_OPTIONS}")
		endforeach()
	endif()

	if(PROFILE_MODELS)
		foreach(MODEL IN LISTS MODELS.PROFILING)
			add_executable(profiling.${MODEL} performance/profiling/models/${MODEL}/profiler.cpp)
			target_link_libraries(profiling.${MODEL} PUBLIC ATEAMS++)
			target_compile_options(profiling.${MODEL} PUBLIC "${PROFILE_COMPILE_OPTIONS}")
			target_include_directories(profiling.${MODEL} PUBLIC performance)
		endforeach()
	endif()

	# if(PROFILE_TOPOLOGY)
	# 	foreach(FUNCTION IN LISTS TOPOLOGY.PROFILING)
	# 		add_executable(profiling.${FUNCTION} performance/profiling.${FUNCTION}.cpp)
	# 		target_link_libraries(profiling.${FUNCTION} PUBLIC ATEAMS++)
	# 		target_compile_options(profiling.${FUNCTION} PUBLIC "${PROFILE_COMPILE_OPTIONS}")
	# 	endforeach()
	# endif()

	# if(PROFILE_ARITHMETIC)
	# 	foreach(FUNCTION IN LISTS ARITHMETIC.PROFILING)
	# 		add_executable(profiling.${FUNCTION} performance/profiling.${FUNCTION}.cpp)
	# 		target_link_libraries(profiling.${FUNCTION} PUBLIC ATEAMS++)
	# 		target_compile_options(profiling.${FUNCTION} PUBLIC "${PROFILE_COMPILE_OPTIONS}")
	# 	endforeach()
	# endif()
endif()