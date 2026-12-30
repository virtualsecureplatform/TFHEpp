file(GLOB_RECURSE test_sources RELATIVE "${CMAKE_CURRENT_LIST_DIR}" "*.cpp")

file(COPY test.sh DESTINATION ${CMAKE_CURRENT_BINARY_DIR} FILE_PERMISSIONS OWNER_READ OWNER_EXECUTE)
file(COPY show_info.sh DESTINATION ${CMAKE_CURRENT_BINARY_DIR} FILE_PERMISSIONS OWNER_READ OWNER_EXECUTE)
file(COPY benchmark_docker.sh DESTINATION ${CMAKE_CURRENT_BINARY_DIR} FILE_PERMISSIONS OWNER_READ OWNER_EXECUTE)

set(test_directories common tfhe bfv clpx ckks gl)

# The default 128-bit parameter set is the only one whose TRLWE levels all use
# k=1 keys and that provides the multi-limb scheme scaffolds; tests requiring
# them are skipped for the alternative parameter sets.
set(default_parameter_set ON)
if(USE_80BIT_SECURITY
   OR USE_COMPRESS
   OR USE_CGGI19
   OR USE_BLOCK_BINARY
   OR USE_CONCRETE
   OR USE_TFHE_RS
   OR USE_TERNARY)
    set(default_parameter_set OFF)
endif()

foreach(test_source ${test_sources})
    get_filename_component(test_name ${test_source} NAME_WE)
    get_filename_component(test_dir ${test_source} DIRECTORY)
    if(test_name STREQUAL "spqlios_intl_fft" AND NOT TARGET spqlios-intl)
        continue()
    endif()
    if(test_name STREQUAL "ckks_sigma256_gates" AND NOT USE_LVL1_SIGMA256)
        continue()
    endif()
    if((test_name STREQUAL "bfv_scheme_switch" OR
        test_name STREQUAL "bfv16_reverse" OR
        test_name STREQUAL "ckks_ram_setup" OR
        test_name STREQUAL "ckks_ram_fixture_check" OR
        test_name STREQUAL "ckks_ram_output_switch_benchmark" OR
        test_name STREQUAL "ckks_narrow_ll14_retuned_ram" OR
        test_name STREQUAL "ckks_tlwe_coefficient_packing" OR
        test_name STREQUAL "ckks_integer_multiplication" OR
        test_name STREQUAL "cmux_double_decomposition") AND NOT default_parameter_set)
        # These switching tests require the default k=1 level topology.
        continue()
    endif()
    if((test_name STREQUAL "blockbinary_blindrotatefft" OR
        test_name STREQUAL "blockbinary_nand") AND NOT USE_BLOCK_BINARY)
        continue()
    endif()
    if(test_name MATCHES "^largelut" AND NOT default_parameter_set)
        # largelut R2RPKS requires k=1 TRLWE keys.
        continue()
    endif()
    if(test_name STREQUAL "trlwemult" AND USE_CONCRETE)
        # Standard BFV TRLWE multiplication and its relinearization key encode
        # one ring-key polynomial; Concrete's active lvl1 ring has k=2.
        continue()
    endif()
    if(test_name STREQUAL "batchboot" AND NOT default_parameter_set)
        # The BatchBoot integration test exercises the default k=1 level-1
        # ring and the default four-row level-2 circuit-bootstrap gadget.
        continue()
    endif()
    if(test_dir STREQUAL "gl" AND NOT default_parameter_set)
        # GL uses the active-level 128-bit/multi-limb CKKS arithmetic backend.
        continue()
    endif()
    if(test_name STREQUAL "gatebootstrappingtlwe2tlwedoubledecomposition"
       AND USE_BLOCK_BINARY)
        # The block-binary FFT blind rotation only supports lbar = 1.
        continue()
    endif()
    add_executable(${test_name} ${test_source})
    if((test_name STREQUAL "ckks_narrow_benchmark" OR
        test_name STREQUAL "ckks_narrow_basis_replay" OR
        test_name STREQUAL "ckks_narrow_ll14_retained_fbs" OR
        test_name STREQUAL "ckks_narrow_ll14_packed_fbs" OR
        test_name STREQUAL "ckks_narrow_ll14_packed_complex_fbs" OR
        test_name STREQUAL "ckks_narrow_ll14_ntt_fbs" OR
        test_name STREQUAL "ckks_narrow_ll14_basis_ntt_fbs" OR
        test_name STREQUAL "ckks_narrow_ll14_native_auto_setup" OR
        test_name MATCHES "^ckks_narrow_ll14_retuned_" OR
        test_name STREQUAL "ckks_narrow_ll14_lean37_fbs" OR
        test_name STREQUAL "ckks_narrow_ll14_mixed_fbs" OR
        test_name STREQUAL "ckks_prepared_compact_linear_rns32" OR
        test_name STREQUAL "ckks_tensor_rns32" OR
        test_name STREQUAL "ckks_public_auto_rns32" OR
        test_name STREQUAL "ckks_dd_gadget_rns32" OR
        test_name STREQUAL "ckks_narrow_ll14_ntt_complex_fbs" OR
        test_name STREQUAL "ckks_narrow_auxiliary_probe" OR
        test_name STREQUAL "ckks_narrow_auxiliary_functions" OR
        test_name STREQUAL "ckks_narrow_auxiliary_replay") AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        # This executable instantiates S2C for several parameter types sharing
        # coefficient storage. GCC 13 IPA-ICF reproducibly loses the HT wider-DD
        # S2C signal; otherwise identical builds with ICF disabled pass. Keep
        # these instantiations distinct in both compilation and LTO linking.
        target_compile_options(${test_name} PRIVATE -fno-ipa-icf)
        target_link_options(${test_name} PRIVATE -fno-ipa-icf)
    endif()
    if(test_dir STREQUAL "")
        set(test_output_dir "${CMAKE_CURRENT_BINARY_DIR}")
    else()
        set(test_output_dir "${CMAKE_CURRENT_BINARY_DIR}/${test_dir}")
    endif()
    set_target_properties(${test_name} PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${test_output_dir}"
        RUNTIME_OUTPUT_DIRECTORY_DEBUG "${test_output_dir}"
        RUNTIME_OUTPUT_DIRECTORY_RELEASE "${test_output_dir}"
        RUNTIME_OUTPUT_DIRECTORY_RELWITHDEBINFO "${test_output_dir}"
        RUNTIME_OUTPUT_DIRECTORY_MINSIZEREL "${test_output_dir}")
    if(test_name STREQUAL "spqlios_intl_fft")
        target_link_libraries(${test_name} PRIVATE spqlios-intl)
    elseif(USE_PERF)
        add_compile_definitions(USE_PERF)
        target_link_libraries(${test_name} tfhe++ AES profiler)
    else()
        target_link_libraries(${test_name} tfhe++ AES)
    endif()
    if(test_name STREQUAL "ascon" OR
       test_name STREQUAL "ascon_aes_decrypt_benchmark")
        target_sources(${test_name} PRIVATE
            ${PROJECT_SOURCE_DIR}/thirdparties/ascon-c/crypto_aead/asconaead128/ref/aead.c
            ${PROJECT_SOURCE_DIR}/thirdparties/ascon-c/crypto_hash/asconxof128/ref/hash.c)
        target_include_directories(${test_name} PRIVATE
            ${PROJECT_SOURCE_DIR}/thirdparties/ascon-c/tests)
    endif()
    if(test_dir IN_LIST test_directories)
        list(APPEND test_${test_dir}_targets ${test_name})
    endif()
endforeach(test_source ${test_sources})

foreach(test_dir ${test_directories})
    set(test_targets_var "test_${test_dir}_targets")
    set(test_targets ${${test_targets_var}})
    if(test_targets)
        add_custom_target(test_${test_dir} DEPENDS ${test_targets})
    endif()
endforeach()

# For GMP used in INTorus test
find_library(gmp NAMES gmp gmpxx)
if(gmp)
    add_compile_definitions(ENABLE_LSHTEST)
    target_link_libraries(INTorus gmp)
endif()
