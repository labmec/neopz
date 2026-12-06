# Renumbering has one public stateless class; kernels remain separate translation units.
target_include_directories(pz PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/External>)

set(public_headers
    TPZRenumbering.h
    TPZGraphPartitioner.h
    tpznodesetcompute.h)

set(headers
    ${public_headers}
    TPZRenumberingGraphInternal.h
    fblaswr.h
    rcm.h)

set(sources
    TPZRenumbering.cpp
    TPZRenumberingCuthill.cpp
    TPZRenumberingSloan.cpp
    TPZRenumberingBoost.cpp
    TPZRenumberingLegacySloan.cpp
    TPZRenumberingMetis.cpp
    rcm.cpp
    tpznodesetcompute.cpp)

install(FILES ${public_headers} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/External)
target_sources(pz PRIVATE ${headers} ${sources})
add_subdirectory(sloan)

foreach(header ${public_headers})
    list(APPEND PZ_PUBLIC_HEADERS " ${CMAKE_CURRENT_SOURCE_DIR}/${header}")
endforeach()
set(PZ_PUBLIC_HEADERS ${PZ_PUBLIC_HEADERS} PARENT_SCOPE)
