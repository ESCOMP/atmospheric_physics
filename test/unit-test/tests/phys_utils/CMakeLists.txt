add_pfunit_ctest(phys_utils_tests
  TEST_SOURCES test_atmos_pbl_utils.pf
  TEST_SOURCES test_atmos_string_utils.pf
  TEST_SOURCES test_atmos_rad_utils.pf
  TEST_SOURCES test_sea_level_pressure.pf
  LINK_LIBRARIES phys_utils
)
