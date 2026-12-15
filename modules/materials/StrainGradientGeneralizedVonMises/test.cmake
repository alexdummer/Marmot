# add current directory to the source for the tests
SET(CURR_TEST_SOURCE_DIR "${CMAKE_CURRENT_LIST_DIR}/test")

# Tests for StrainGradientGeneralizedVonMises material
add_marmot_test("TestStrainGradientGeneralizedVonMises" "${CURR_TEST_SOURCE_DIR}/test.cpp" REQUIRES StrainGradientVonMises)
