################################################################################
## Test configurations.                                                       ##
################################################################################

# If we're testing, enable the testing suite.
if (TEST)
	enable_testing()
endif()

list(APPEND COMPLEXES.TESTING
	"Cubical.Zp"
	"Cubical.io"
)

list(APPEND ARITHMETIC.TESTING
	"matmul"
	"kernel"
	"dot"
)

list(APPEND TOPOLOGY.TESTING
	"JIT"
	"parallel"
	"PHAT"
	"split"
	"stagger"
	"standard"
	"twist"
)

list(APPEND MODELS.TESTING
	# "Bernoulli"
	# "InvadedCluster"
	# "Invasion"
	# "Glauber"
	"SwendsenWang"
)

list(APPEND CONFIG.TESTING
	# "SwendsenWang"
	# "Bernoulli"
)

list(APPEND CONFIG.TESTING.DIMENSIONS
	# "2.3"
	# "3.3"
	"4.3"
)

list(APPEND STATISTICS.TESTING
	"Chain"
)

list(APPEND TYPES
	# "Q"
	"Zp"
)

if (TEST)
	if(TEST_CONFIG)
		foreach(MODEL IN LISTS CONFIG.TESTING)
			foreach(DIMENSIONS IN LISTS CONFIG.TESTING.DIMENSIONS)
				add_executable(config.${MODEL}.${DIMENSIONS} tests/config/${MODEL}.${DIMENSIONS}.cpp)
				target_compile_options(config.${MODEL}.${DIMENSIONS} PUBLIC ${TESTING_COMPILE_OPTIONS})

				target_include_directories(config.${MODEL}.${DIMENSIONS} PUBLIC tests)
				target_link_libraries(config.${MODEL}.${DIMENSIONS} PUBLIC ATEAMS++)

				add_test(NAME config.${MODEL}.${DIMENSIONS}.2 COMMAND config.${MODEL}.${DIMENSIONS} 2)
				add_test(NAME config.${MODEL}.${DIMENSIONS}.3 COMMAND config.${MODEL}.${DIMENSIONS} 3)
			endforeach()
		endforeach()
	endif()

	if(TEST_STATISTICS)
		foreach(STATISTIC IN LISTS STATISTICS.TESTING)
			add_executable(statistics.${STATISTIC} tests/statistics/${STATISTIC}.cpp)
			target_include_directories(statistics.${STATISTIC} PUBLIC tests)
			target_link_libraries(statistics.${STATISTIC} PUBLIC ATEAMS++)
			target_compile_options(statistics.${STATISTIC} PUBLIC ${TESTING_COMPILE_OPTIONS})
		endforeach()
	endif()

	foreach(TYPE IN LISTS TYPES)
		# Making sure models are calling all the required subroutines appropriately
		if(TEST_MODELS)
			foreach(MODEL IN LISTS MODELS.TESTING)
				add_executable(${MODEL}.${TYPE} tests/models/${MODEL}.${TYPE}.cpp)
				target_compile_options(${MODEL}.${TYPE} PUBLIC ${TESTING_COMPILE_OPTIONS})

				target_include_directories(${MODEL}.${TYPE} PUBLIC tests)
				target_link_libraries(${MODEL}.${TYPE} PUBLIC ATEAMS++)

				if("${TYPE}" STREQUAL "Q")
					add_test(NAME models.${MODEL}.${TYPE} COMMAND ${MODEL}.${TYPE} 0)
				else()
					add_test(NAME models.${MODEL}.${TYPE}.2 COMMAND ${MODEL}.${TYPE} 2)
					add_test(NAME models.${MODEL}.${TYPE}.3 COMMAND ${MODEL}.${TYPE} 3)
				endif()
			endforeach()
		endif()

		# Making sure complexes work the way we want
		if(TEST_COMPLEXES)
			foreach(COMPLEX IN LISTS COMPLEXES.TESTING)
				add_executable(${COMPLEX} tests/complexes/${COMPLEX}.cpp)
				target_include_directories(${COMPLEX} PUBLIC tests)
				target_link_libraries(${COMPLEX} PUBLIC ATEAMS++)
				target_compile_options(${COMPLEX} PUBLIC ${TESTING_COMPILE_OPTIONS})

				add_test(NAME ${COMPLEX} COMMAND ${COMPLEX})
			endforeach()
		endif()

		# Arithmetic subroutines
		if(TEST_ARITHMETIC)
			foreach(FUNCTION IN LISTS ARITHMETIC.TESTING)
				add_executable(${FUNCTION}.${TYPE} tests/arithmetic/${FUNCTION}.${TYPE}.cpp)
				target_include_directories(${FUNCTION}.${TYPE} PUBLIC tests)
				target_link_libraries(${FUNCTION}.${TYPE} PUBLIC ATEAMS++)
				target_compile_options(${FUNCTION}.${TYPE} PUBLIC ${TESTING_COMPILE_OPTIONS})

				set(COPIES 1000)

				if("${TYPE}" STREQUAL "Q")
					add_test(NAME ${FUNCTION}.${TYPE} COMMAND ${FUNCTION}.${TYPE} 0)
				else()
					# Test for Z/2Z
					add_test(NAME ${FUNCTION}.${TYPE}.2.100x100 COMMAND ${FUNCTION}.${TYPE} 2 100 100 ${COPIES})
					add_test(NAME ${FUNCTION}.${TYPE}.2.100x1000 COMMAND ${FUNCTION}.${TYPE} 2 100 1000 ${COPIES})
					add_test(NAME ${FUNCTION}.${TYPE}.2.1000x100 COMMAND ${FUNCTION}.${TYPE} 2 1000 100 ${COPIES})

					# Test for Z/3Z
					add_test(NAME ${FUNCTION}.${TYPE}.3.100x100 COMMAND ${FUNCTION}.${TYPE} 3 100 100 ${COPIES})
					add_test(NAME ${FUNCTION}.${TYPE}.3.100x1000 COMMAND ${FUNCTION}.${TYPE} 3 100 1000 ${COPIES})
					add_test(NAME ${FUNCTION}.${TYPE}.3.1000x100 COMMAND ${FUNCTION}.${TYPE} 3 1000 100 ${COPIES})
				endif()
			endforeach()
		endif()

		# Topological support subroutines
		if(TEST_TOPOLOGY)
			foreach(FUNCTION IN LISTS TOPOLOGY.TESTING)
				add_executable(persistence.${FUNCTION}.${TYPE} tests/topology/persistence.${FUNCTION}.${TYPE}.cpp)
				target_include_directories(persistence.${FUNCTION}.${TYPE} PUBLIC tests)
				target_link_libraries(persistence.${FUNCTION}.${TYPE} PUBLIC ATEAMS++)
				target_compile_options(persistence.${FUNCTION}.${TYPE} PUBLIC ${TESTING_COMPILE_OPTIONS})

				if("${TYPE}" STREQUAL "Q")
					add_test(NAME topology.persistence.${FUNCTION}.${TYPE} COMMAND persistence.${FUNCTION}.${TYPE} 0)
				else()
					add_test(NAME topology.persistence.${FUNCTION}.${TYPE}.2 COMMAND persistence.${FUNCTION}.${TYPE} 2)
					add_test(NAME topology.persistence.${FUNCTION}.${TYPE}.3 COMMAND persistence.${FUNCTION}.${TYPE} 3)
				endif()
			endforeach()
		endif()
	endforeach()
endif()


