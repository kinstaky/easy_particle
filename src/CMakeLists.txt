add_library(
	particle
	particle.cpp
	kinematics.cpp
	nuclear_data.cpp
	# path_manager.cpp
)

target_compile_features(particle PUBLIC cxx_std_17)

target_include_directories(
	particle
	PUBLIC
		$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
		$<INSTALL_INTERFACE:include>
)

target_link_libraries(
	particle
	PUBLIC
		catima
		Eigen3::Eigen
)

install(TARGETS particle)
install(DIRECTORY ${PROJECT_SOURCE_DIR}/include/ DESTINATION include)
