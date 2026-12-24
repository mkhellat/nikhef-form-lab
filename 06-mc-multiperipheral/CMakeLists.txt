# Real CMake build for Topic 6 C gates (numeric + kinc2-driver).
# Portable across Linux / macOS / Windows. Extended-precision digit-loss
# tests self-skip when long double is not wider than double (MSVC).
#
#   cmake -S . -B build
#   cmake --build build
#   ctest --test-dir build --output-on-failure

cmake_minimum_required(VERSION 3.16)
project(nikhef_form_lab_mumu LANGUAGES C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

include(CTest)
enable_testing()

set(MUMU_ROOT ${CMAKE_CURRENT_SOURCE_DIR})
set(NUMERIC_DIR ${MUMU_ROOT}/numeric)
set(KINC2_DIR ${MUMU_ROOT}/kinc2)
set(DRIVER_DIR ${MUMU_ROOT}/kinc2-driver)
set(CDC_DIR ${MUMU_ROOT}/cdc_fp)
set(ME_DIR ${MUMU_ROOT}/me)

# libm is separate on Unix; folded into the CRT on MSVC.
set(MUMU_MATH_LIBS "")
if(NOT MSVC)
  list(APPEND MUMU_MATH_LIBS m)
endif()

# ---- numeric (header-only evaluators + gates) ----

add_executable(check_stable_c ${NUMERIC_DIR}/check_stable_c.c)
target_include_directories(check_stable_c PRIVATE ${NUMERIC_DIR})
target_link_libraries(check_stable_c PRIVATE ${MUMU_MATH_LIBS})
add_test(NAME check_stable_c COMMAND $<TARGET_FILE:check_stable_c>)

add_executable(digit_loss_mij ${NUMERIC_DIR}/digit_loss_mij.c)
target_include_directories(digit_loss_mij PRIVATE ${NUMERIC_DIR})
target_link_libraries(digit_loss_mij PRIVATE ${MUMU_MATH_LIBS})
add_test(NAME digit_loss_mij COMMAND $<TARGET_FILE:digit_loss_mij>)

add_executable(digit_loss_naive ${NUMERIC_DIR}/digit_loss_naive.c)
target_include_directories(digit_loss_naive PRIVATE ${NUMERIC_DIR})
target_link_libraries(digit_loss_naive PRIVATE ${MUMU_MATH_LIBS})

add_executable(mc_digit_loss ${NUMERIC_DIR}/mc_digit_loss.c)
target_include_directories(mc_digit_loss PRIVATE ${NUMERIC_DIR})
target_link_libraries(mc_digit_loss PRIVATE ${MUMU_MATH_LIBS})

# ---- vendored kinc2 (static lib) ----

# pickin_corrected.c: kinc2/pickin.c with the s2-root erratum of issue
# #125 fixed (line 159); kinc2/ stays verbatim.
add_library(kinc2 STATIC
  ${KINC2_DIR}/orient.c
  ${DRIVER_DIR}/pickin_corrected.c
  ${KINC2_DIR}/mapt.c
  ${KINC2_DIR}/mapw.c
  ${KINC2_DIR}/mapla.c
  ${KINC2_DIR}/ipow.c
  ${KINC2_DIR}/iipow.c
  ${KINC2_DIR}/ranf.c
  ${KINC2_DIR}/gamgam.c
  ${KINC2_DIR}/peripp.c
  ${KINC2_DIR}/pi0.c
)
target_include_directories(kinc2 PUBLIC ${KINC2_DIR})
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
  target_compile_options(kinc2 PRIVATE -Wno-unused-parameter)
endif()

# ---- kinc2-driver gates ----

add_executable(check_eemm_gamgam ${DRIVER_DIR}/check_eemm_gamgam.c)
target_include_directories(check_eemm_gamgam PRIVATE ${NUMERIC_DIR})
target_link_libraries(check_eemm_gamgam PRIVATE kinc2 ${MUMU_MATH_LIBS})
add_test(NAME check_eemm_gamgam COMMAND $<TARGET_FILE:check_eemm_gamgam>)

add_executable(digit_loss_eemm_gamgam ${DRIVER_DIR}/digit_loss_eemm_gamgam.c)
target_include_directories(digit_loss_eemm_gamgam PRIVATE ${NUMERIC_DIR})
target_link_libraries(digit_loss_eemm_gamgam PRIVATE kinc2 ${MUMU_MATH_LIBS})
add_test(NAME digit_loss_eemm_gamgam COMMAND $<TARGET_FILE:digit_loss_eemm_gamgam>)

add_executable(mc_digit_loss_eemm_gamgam ${DRIVER_DIR}/mc_digit_loss_eemm_gamgam.c)
target_include_directories(mc_digit_loss_eemm_gamgam PRIVATE ${NUMERIC_DIR})
target_link_libraries(mc_digit_loss_eemm_gamgam PRIVATE kinc2 ${MUMU_MATH_LIBS})
add_test(NAME mc_digit_loss_eemm_gamgam COMMAND $<TARGET_FILE:mc_digit_loss_eemm_gamgam>)

# CDC-60 naive vs IEEE reference. Does not skip when long double is
# not wider than double: the soft-float word is 48 bits on every host.
add_executable(digit_loss_eemm_cdc
  ${DRIVER_DIR}/digit_loss_eemm_cdc.c
  ${CDC_DIR}/cdc_fp.c
  ${ME_DIR}/eval_naive_cdc.c
  ${ME_DIR}/dressed_naive_cdc.c
)
target_include_directories(digit_loss_eemm_cdc PRIVATE
  ${NUMERIC_DIR} ${CDC_DIR} ${ME_DIR})
target_link_libraries(digit_loss_eemm_cdc PRIVATE kinc2 ${MUMU_MATH_LIBS})
add_test(NAME digit_loss_eemm_cdc COMMAND $<TARGET_FILE:digit_loss_eemm_cdc>)

# pi0 |M|^2 (vendored pi0.c + issue #82 erratum) vs an explicit trace.
add_executable(check_pi0_trace ${DRIVER_DIR}/check_pi0_trace.c
  ${DRIVER_DIR}/pi0_corrected.c)
target_link_libraries(check_pi0_trace PRIVATE kinc2 ${MUMU_MATH_LIBS})
add_test(NAME check_pi0_trace COMMAND $<TARGET_FILE:check_pi0_trace>)
set_tests_properties(check_pi0_trace PROPERTIES
  PASS_REGULAR_EXPRESSION "PASS: check_pi0_trace" FAIL_REGULAR_EXPRESSION "FAIL"
  TIMEOUT 60)

# pickin's levi.dd2 vs its root-free form (issue #125).
add_executable(check_pickin_roots ${DRIVER_DIR}/check_pickin_roots.c)
target_link_libraries(check_pickin_roots PRIVATE kinc2 ${MUMU_MATH_LIBS})
add_test(NAME check_pickin_roots COMMAND $<TARGET_FILE:check_pickin_roots>)
set_tests_properties(check_pickin_roots PROPERTIES
  PASS_REGULAR_EXPRESSION "PASS: check_pickin_roots" FAIL_REGULAR_EXPRESSION "FAIL"
  TIMEOUT 60)

# ---- VEGAS drivers (vegas/ copy) ----

add_library(vegas_lib STATIC ${MUMU_ROOT}/vegas/vegas.c)
target_include_directories(vegas_lib PUBLIC ${MUMU_ROOT}/vegas)
# vegas.c calls ipow/iipow from kinc2 (static-lib order matters on GNU ld).
target_link_libraries(vegas_lib PUBLIC kinc2 ${MUMU_MATH_LIBS})

# Toy integrals and the per-point hook tests (well under 1 s).
add_executable(test_vegas_toy ${MUMU_ROOT}/vegas/test_vegas_toy.c)
target_link_libraries(test_vegas_toy PRIVATE vegas_lib ${MUMU_MATH_LIBS})
add_test(NAME vegas_toy COMMAND $<TARGET_FILE:test_vegas_toy>)
set_tests_properties(vegas_toy PROPERTIES
  PASS_REGULAR_EXPRESSION "PASS: vegas_toy" FAIL_REGULAR_EXPRESSION "FAIL"
  TIMEOUT 60)

# pi0 2->3 VEGAS scan; --check exit status is the verdict (~11 s locally).
# pi0_corrected.c adds the pi0.c part4 erratum (issue #82); kinc2/ stays
# verbatim.
add_executable(xsec_pi0_vegas ${DRIVER_DIR}/xsec_pi0_vegas.c
  ${DRIVER_DIR}/pi0_corrected.c)
target_link_libraries(xsec_pi0_vegas PRIVATE kinc2 vegas_lib ${MUMU_MATH_LIBS})
add_test(NAME xsec_pi0_vegas
  COMMAND $<TARGET_FILE:xsec_pi0_vegas> --check --calls 300000 --iters 10)
set_tests_properties(xsec_pi0_vegas PROPERTIES
  PASS_REGULAR_EXPRESSION "PASS: xsec_pi0_vegas" FAIL_REGULAR_EXPRESSION "FAIL"
  TIMEOUT 120)

# eemm 2->4 VEGAS driver. Uses getopt_long (<getopt.h>), which MSVC lacks,
# so it is built only where that header exists (Linux, macOS, MinGW).
include(CheckIncludeFile)
check_include_file(getopt.h MUMU_HAVE_GETOPT_H)
if(MUMU_HAVE_GETOPT_H)
  add_executable(eemm_vegas
    ${MUMU_ROOT}/eemm/eemm_vegas.c
    ${CDC_DIR}/cdc_fp.c
    ${ME_DIR}/eval_naive_cdc.c
    ${ME_DIR}/dressed_naive_cdc.c
  )
  target_include_directories(eemm_vegas PRIVATE ${NUMERIC_DIR} ${CDC_DIR} ${ME_DIR})
  target_link_libraries(eemm_vegas PRIVATE kinc2 vegas_lib ${MUMU_MATH_LIBS})
  add_test(NAME eemm_vegas COMMAND $<TARGET_FILE:eemm_vegas>)
  add_test(NAME eemm_vegas_peripp COMMAND $<TARGET_FILE:eemm_vegas> peripp)
  set_tests_properties(eemm_vegas PROPERTIES
    PASS_REGULAR_EXPRESSION "PASS: eemm_vegas(\r?\n|$)" FAIL_REGULAR_EXPRESSION "FAIL" TIMEOUT 120)
  set_tests_properties(eemm_vegas_peripp PROPERTIES
    PASS_REGULAR_EXPRESSION "PASS: eemm_vegas_peripp" FAIL_REGULAR_EXPRESSION "FAIL" TIMEOUT 120)
else()
  message(STATUS "getopt.h not found: skipping eemm_vegas")
endif()
