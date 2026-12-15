SET(CURR_TEST_SOURCE_DIR "${CMAKE_CURRENT_LIST_DIR}/test")

add_marmot_test("TestStrainGradientCell" "${CURR_TEST_SOURCE_DIR}/test.cpp" REQUIRES StrainGradientLinearElastic)

# benchmark problems with analytical solutions, solved with RKPM (StrainGradientParticle) and with MPM on B-spline grids
add_marmot_test("TestStrainGradientBenchmarks" "${CURR_TEST_SOURCE_DIR}/benchmarks.cpp"
  REQUIRES StrainGradientParticle StrainGradientLinearElastic StrainGradientHyperelasticity
           StrainGradientFiniteStrainVonMises)

# localization with softening plasticity: mesh objectivity of the strain gradient continuum
add_marmot_test("TestStrainGradientLocalization" "${CURR_TEST_SOURCE_DIR}/localization.cpp"
  REQUIRES StrainGradientParticle StrainGradientVonMises StrainGradientFiniteStrainVonMises)

# localization with ideal plasticity and damage: mesh objectivity, and the role of the damage of the double stress
add_marmot_test("TestStrainGradientDamageLocalization" "${CURR_TEST_SOURCE_DIR}/damageLocalization.cpp"
  REQUIRES StrainGradientParticle StrainGradientVonMisesDamage)
