# DIII-D VDE (VDE, thermal quench, current quench) with oft_mugtok_td
# Shared helpers: ../tokamak_common (library mug_driver_common)
oft_add_exe( diiid_vde.F90 )
target_link_libraries( diiid_vde mug_driver_common )
