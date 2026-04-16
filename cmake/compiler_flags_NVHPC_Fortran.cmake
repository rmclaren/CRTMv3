####################################################################
# FLAGS COMMON TO ALL BUILD TYPES
####################################################################

set( CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -Mfree -Mpreprocess" )

if( HAVE_AUTOPROFILE )
  set( CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -Minstrument=functions" )
endif()

####################################################################
# RELEASE FLAGS
####################################################################

set( CMAKE_Fortran_FLAGS_RELEASE "-O3 -fast -mp" )

####################################################################
# DEBUG FLAGS
####################################################################

set( CMAKE_Fortran_FLAGS_DEBUG "-O0 -g -Mbounds -Mchkptr -Ktrap=fp -mp" )

####################################################################
# RELWITHDEBINFO FLAGS
####################################################################

set( CMAKE_Fortran_FLAGS_RELWITHDEBINFO "-O2 -g -mp" )

####################################################################
# BIT REPRODUCIBLE FLAGS
####################################################################

set( CMAKE_Fortran_FLAGS_BIT "-O2 -Kieee -Mpfi -Mnofma -mp" )

####################################################################
# LINK FLAGS
####################################################################

set( CMAKE_Fortran_LINK_FLAGS "-mp" )

####################################################################
# Notes:
# - `-mp` enables OpenMP support with NVHPC.
# - `-Mpreprocess` is useful for the CRTM sources that rely on preprocessing.
# - NVIDIA GPU offload flags are added at the target level when
#   `CRTM_ENABLE_NVIDIA_GPU=ON`.

