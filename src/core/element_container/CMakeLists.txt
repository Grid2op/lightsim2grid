list(APPEND SOURCES
    "${CMAKE_CURRENT_SOURCE_DIR}/GenericContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/ShuntContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/TrafoContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/LoadContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/StorageContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/GeneratorContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/SGenContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/ConverterStationContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/RegulatedElements.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/SvcContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/HvdcLineContainer.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/LineContainer.cpp"
)
set(SOURCES ${SOURCES} PARENT_SCOPE)
