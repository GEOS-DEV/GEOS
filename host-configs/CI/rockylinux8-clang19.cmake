include(/spack-generated.cmake)

# Clang 19 can reject the AVX10 features detected on GitHub-hosted runners.
string(REPLACE "-march=native -mtune=native" "-march=x86-64 -mtune=generic"
       release_flags "${CMAKE_CXX_FLAGS_RELEASE}")
set(CMAKE_CXX_FLAGS_RELEASE "${release_flags}" CACHE STRING "Release C++ flags" FORCE)
unset(release_flags)
