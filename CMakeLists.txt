cmake_minimum_required(VERSION 3.22)
project(MolecularSynth VERSION 0.1.0 LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 17)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(JUCE_PATH "$ENV{HOME}/Development/Libs/JUCE" CACHE PATH "JUCE checkout")
add_subdirectory(${JUCE_PATH} juce EXCLUDE_FROM_ALL)
juce_add_plugin(MolecularSynth PRODUCT_NAME "Molecular Synth" COMPANY_NAME teamaxe BUNDLE_ID com.teamaxe.MolecularSynth
  PLUGIN_MANUFACTURER_CODE Tmax PLUGIN_CODE Mols IS_SYNTH TRUE NEEDS_MIDI_INPUT TRUE
  FORMATS Standalone AU VST3 COPY_PLUGIN_AFTER_BUILD FALSE)
juce_generate_juce_header(MolecularSynth)
file(GLOB MOLS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/Resources/*.mol)
juce_add_binary_data(Molecules SOURCES ${MOLS} docs/logos/mica-lab-white.svg)
target_sources(MolecularSynth PRIVATE Source/Plugin.cpp)
target_compile_definitions(MolecularSynth PUBLIC JUCE_WEB_BROWSER=0 JUCE_USE_CURL=0 JUCE_VST3_CAN_REPLACE_VST2=0 JUCE_MODAL_LOOPS_PERMITTED=1)
target_link_libraries(MolecularSynth PRIVATE Molecules juce::juce_audio_utils
  PUBLIC juce::juce_recommended_config_flags juce::juce_recommended_warning_flags)
# Checks the finished plugin without a host, and saves a picture of its window.
add_executable(plugin_test EXCLUDE_FROM_ALL Tests/plugin_test.cpp)
target_include_directories(plugin_test PRIVATE $<TARGET_PROPERTY:MolecularSynth,INCLUDE_DIRECTORIES>)
target_compile_definitions(plugin_test PRIVATE $<TARGET_PROPERTY:MolecularSynth,COMPILE_DEFINITIONS>)
target_link_libraries(plugin_test PRIVATE MolecularSynth)
