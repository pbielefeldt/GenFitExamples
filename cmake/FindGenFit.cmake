# FindGenFit.cmake — locate GenFit2 and provide the imported target
# genfit::genfit2.
#
# GenFit2 is located through the environment variables GENFIT (library
# directory) and GENFIT_INCDIR (include directory). These are already set
# inside the docker.io/pbielefeldt/genfit:* container images
# (GENFIT=/opt/genfit/lib, GENFIT_INCDIR=/opt/genfit/include). For a manual
# installation export e.g.
#   export GENFIT=.../genfit/lib/
#   export GENFIT_INCDIR=${GENFIT}/../include/
#   export LD_LIBRARY_PATH=${GENFIT}:${LD_LIBRARY_PATH}

# HINTS (not PATHS) so that $GENFIT / $GENFIT_INCDIR take priority over any
# system-wide GenFit installation.
find_path(GENFIT_INCLUDE_DIR
    NAMES AbsTrackRep.h
    HINTS $ENV{GENFIT_INCDIR}
    DOC "GenFit2 include directory"
)

find_library(GENFIT_LIBRARY
    NAMES genfit2
    HINTS $ENV{GENFIT}
    DOC "GenFit2 library"
)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(GenFit
    REQUIRED_VARS GENFIT_LIBRARY GENFIT_INCLUDE_DIR
)

if(GenFit_FOUND AND NOT TARGET genfit::genfit2)
    add_library(genfit::genfit2 UNKNOWN IMPORTED)
    set_target_properties(genfit::genfit2 PROPERTIES
        IMPORTED_LOCATION "${GENFIT_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${GENFIT_INCLUDE_DIR}"
    )
endif()

mark_as_advanced(GENFIT_INCLUDE_DIR GENFIT_LIBRARY)
