# Shared helpers of the MUG tokamak drivers (SPARC/sparc_vde, DIIID/diiid_vde): device/equilibrium loading,
# resistivity by region, initial n/T, axis height, coil-current tables (mug_driver_init) and the adaptive dt
# controller (mug_dt_control). Drivers link mug_driver_common, which also exports its Fortran module folder.
add_library( mug_driver_common STATIC mug_dt_control.F90 mug_driver_init.F90 )
target_link_libraries( mug_driver_common ${OFT_LIBS} ${EXT_LIBS} )
target_include_directories( mug_driver_common PUBLIC ${CMAKE_CURRENT_BINARY_DIR} )
