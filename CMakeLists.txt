cmake_minimum_required(VERSION 3.28)
project(LabDSA CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra -Wpedantic -Wshadow -Wconversion)
endif ()

# Target 1: AVL Tree Executable
add_executable(avl_tree
        AVL/main.cpp
        AVL/AVLTree.hpp
)
target_include_directories(avl_tree PRIVATE AVL)

# Target 2: Heaps Executable
add_executable(heaps
        Heaps/heaps.cpp
)
target_include_directories(heaps PRIVATE Heaps)

# Target 3: Trie Trees
add_executable(trie
        TrieTrees/trie.cpp)
target_include_directories(trie PRIVATE TrieTrees)

# Target 4: BTrees
add_executable(btrees BTrees/btrees.cpp)
target_include_directories(btrees PRIVATE BTrees)

# Target 5: Dijkstra
add_executable(dijkstra Dijkstra/Dijkstra.cpp)
target_include_directories(dijkstra PRIVATE Dijkstra)

# Target 6: Roy-Floyd
add_executable(roy_floyd Roy-Floyd/royfloyd.cpp)
target_include_directories(roy_floyd PRIVATE Roy-Floyd)

# Target 7: Prim Kruskal
add_executable(prim_kruskal PrimKruskal/prim_kruskal.cpp)
target_include_directories(prim_kruskal PRIVATE PrimKruskal)

# Target 8: Maximum Flow
add_executable(max_flow MaxFlow/maxflow.cpp)
target_include_directories(max_flow PRIVATE MaxFlow)

# Target 9: Substring Search - Knuth-Morris-Pratt
add_custom_command(
        OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/input.in
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/KMP/input.in
        ${CMAKE_CURRENT_BINARY_DIR}/input.in
        DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/KMP/input.in
)
add_executable(kmp KMP/kmp.cpp KMP/input.in ${CMAKE_CURRENT_BINARY_DIR}/input.in)
target_include_directories(kmp PRIVATE KMP)
