# mom_add_test(<test name> <source>): one executable per test, linked to the
# precompiled library and built with the project warnings.
function(mom_add_test name source)
    get_filename_component(executable "${source}" NAME_WE)
    add_executable(${executable} ${source})
    target_link_libraries(${executable} PRIVATE MOM::MOM mom_warnings)
    set_target_properties(${executable} PROPERTIES CXX_EXTENSIONS OFF)
    add_test(NAME ${name} COMMAND ${executable})
endfunction()

mom_add_test(LoopBenchmark        test_loop_benchmark.cpp)
mom_add_test(VerifyAllVariants    test_verify_all_variants.cpp)
mom_add_test(ReporterUsageExample reporter_usage_example.cpp)

if(MOM_USE_DICTIONARY)
    mom_add_test(DictionarySetup test_dictionary_setup.cpp)
endif()
