set_property(DIRECTORY PROPERTY LABELS neutral)


add_library(neutral OBJECT neutral.f90
$<TARGET_OBJECTS:grid>
)
target_link_libraries(neutral PRIVATE gemini3d_config const reader meshobj
inputdata
neutraldata
)
target_compile_options(neutral PRIVATE $<$<AND:$<BOOL:${WIN32}>,$<COMPILE_LANG_AND_ID:Fortran,IntelLLVM>>:/heap-arrays>)


add_library(neutral_background OBJECT neutral_background_mod.f90 atmos.f90 wind.f90
$<$<NOT:$<BOOL:${gemini3d_hwm14}>>:${PROJECT_SOURCE_DIR}/src/vendor/hwm14_dummy.f90>
$<TARGET_OBJECTS:grid>
)
if(gemini3d_msis2)
  target_sources(neutral_background PRIVATE msis21_atmos.f90)
else()
  target_sources(neutral_background PRIVATE msis21_atmos_dummy.f90)
endif()
target_link_libraries(neutral_background PRIVATE gemini3d_config const reader meshobj interp mpimod grid
timeutils
inputdata
neutraldataBG
neutral
h5fortran::h5fortran
MPI::MPI_Fortran
msis::msis
$<$<BOOL:${gemini3d_hwm14}>:hwm14::hwm_ifc>
ffilesystem::filesystem
)


add_library(neutral_perturbations OBJECT neutral_perturbations_mod.f90
$<TARGET_OBJECTS:grid>
)
target_link_libraries(neutral_perturbations PRIVATE gemini3d_config const reader meshobj interp mpimod grid
timeutils
inputdata
neutral neutraldata neutraldata3D neutraldata3D_fclaw neutraldata3D_mpi neutraldata3D_geog_mpi neutraldata3D_geom_mpi
neutraldata2D neutraldata2Dcart neutraldata2Daxisymm
neutraldata3D_fclaw neutraldata3D_fclaw_3Dx neutraldata3D_fclaw_axisymm
h5fortran::h5fortran
MPI::MPI_Fortran
msis::msis
$<$<BOOL:${gemini3d_hwm14}>:hwm14::hwm_ifc>
ffilesystem::filesystem
)
