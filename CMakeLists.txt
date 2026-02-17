cmake_minimum_required(VERSION 3.16)
project(Atoms LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find packages
find_package(OpenGL REQUIRED)
find_package(glfw3 REQUIRED)
find_package(GLEW REQUIRED)
find_package(glm REQUIRED)

# 2D Bohr model
add_executable(atom src/atom.cpp)
target_link_libraries(atom PRIVATE OpenGL::GL GLEW::GLEW glfw glm::glm)

# Realtime 3D orbital visualizer
add_executable(atom_realtime src/atom_realtime.cpp)
target_link_libraries(atom_realtime PRIVATE OpenGL::GL GLEW::GLEW glfw glm::glm)

# Raytracer (ported to OpenGL 3.3 for macOS compatibility)
add_executable(atom_raytracer src/atom_raytracer.cpp)
target_link_libraries(atom_raytracer PRIVATE OpenGL::GL GLEW::GLEW glfw glm::glm)

if(APPLE)
    # Suppress OpenGL deprecation warnings on macOS
    target_compile_definitions(atom PRIVATE GL_SILENCE_DEPRECATION)
    target_compile_definitions(atom_realtime PRIVATE GL_SILENCE_DEPRECATION)
    target_compile_definitions(atom_raytracer PRIVATE GL_SILENCE_DEPRECATION)
endif()
