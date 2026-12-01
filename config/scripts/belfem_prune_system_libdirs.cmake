# Remove the system library directories ( /usr/lib64, /usr/lib, /lib64, /lib and the Debian
# multiarch dir ) from a list of rpath entries. GNU ld resolves a shared library's DT_NEEDED
# through -rpath first, so a system copy ( e.g. PMIx ) would shadow the toolchain prefix.
# Entries are compared by real path, trailing slashes stripped; the rest keep their order.
function( belfem_prune_system_libdirs aListVar )
    set( tSystemLibdirs /usr/lib64 /usr/lib /lib64 /lib )
    if( CMAKE_LIBRARY_ARCHITECTURE )
        list( APPEND tSystemLibdirs
              "/usr/lib/${CMAKE_LIBRARY_ARCHITECTURE}"
              "/lib/${CMAKE_LIBRARY_ARCHITECTURE}" )
    endif()
    set( tSystemReal )
    foreach( tDir ${tSystemLibdirs} )
        get_filename_component( tDir "${tDir}" REALPATH )
        list( APPEND tSystemReal "${tDir}" )
    endforeach()
    set( tPruned )
    foreach( tItem ${${aListVar}} )
        string( REGEX REPLACE "/+$" "" tItem "${tItem}" )
        get_filename_component( tReal "${tItem}" REALPATH )
        if( NOT tReal IN_LIST tSystemReal )
            list( APPEND tPruned "${tItem}" )
        endif()
    endforeach()
    set( ${aListVar} "${tPruned}" PARENT_SCOPE )
endfunction()
