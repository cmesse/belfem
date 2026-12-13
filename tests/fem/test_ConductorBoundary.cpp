/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#include <gtest/gtest.h>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#include "typedefs.hpp"
#include "commtools.hpp"
#include "cl_Cell.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_FEM_Kernel.hpp"

using namespace belfem;

namespace
{
    class ScratchDir
    {
        std::string mPath ;

    public:

        explicit ScratchDir( const std::string & aName )
        {
            std::string tTemplate = ::testing::TempDir() + aName + "_XXXXXX" ;
            if ( mkdtemp( tTemplate.data() ) == nullptr )
            {
                throw std::runtime_error( "could not create a directory from " + tTemplate );
            }
            mPath = tTemplate + "/" ;
        }

        ScratchDir( const ScratchDir & ) = delete ;
        ScratchDir( ScratchDir && ) = delete ;
        ScratchDir & operator=( const ScratchDir & ) = delete ;
        ScratchDir & operator=( ScratchDir && ) = delete ;

        ~ScratchDir()
        {
            std::error_code tIgnored ;
            std::filesystem::remove_all( mPath, tIgnored );
        }

        const std::string &
        path() const
        {
            return mPath ;
        }

        std::string
        write( const std::string & aName, const std::string & aBody ) const
        {
            const std::string tPath = mPath + aName ;
            std::ofstream tFile( tPath );
            tFile << aBody ;
            if ( ! tFile )
            {
                throw std::runtime_error( "could not write " + tPath );
            }
            return tPath ;
        }
    };

    class WorkingDir
    {
        std::filesystem::path mPrevious ;

    public:

        explicit WorkingDir( const std::string & aPath ) :
            mPrevious( std::filesystem::current_path() )
        {
            std::filesystem::current_path( aPath );
        }

        WorkingDir( const WorkingDir & ) = delete ;
        WorkingDir( WorkingDir && ) = delete ;
        WorkingDir & operator=( const WorkingDir & ) = delete ;
        WorkingDir & operator=( WorkingDir && ) = delete ;

        ~WorkingDir()
        {
            std::error_code tIgnored ;
            std::filesystem::current_path( mPrevious, tIgnored );
        }
    };

    //! .msh 2.2 text; both element tags are the group id
    class MeshText
    {
        index_t mNumNodes = 0 ;
        index_t mNumElements = 0 ;
        std::string mNodes ;
        std::string mElements ;

    public:

        id_t
        node( const real aX, const real aY, const real aZ = 0.0 )
        {
            mNodes += std::to_string( ++mNumNodes ) + " " + std::to_string( aX ) + " "
                    + std::to_string( aY ) + " " + std::to_string( aZ ) + "\n" ;
            return mNumNodes ;
        }

        void
        add( const uint aGmshType, const id_t aTag, const Cell< id_t > & aNodes )
        {
            mElements += std::to_string( ++mNumElements ) + " " + std::to_string( aGmshType ) + " 2 "
                       + std::to_string( aTag ) + " " + std::to_string( aTag );
            for ( id_t tNode : aNodes )
            {
                mElements += " " + std::to_string( tNode );
            }
            mElements += "\n" ;
        }

        std::string
        text() const
        {
            return "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n" + std::to_string( mNumNodes ) + "\n" + mNodes
                 + "$EndNodes\n$Elements\n" + std::to_string( mNumElements ) + "\n" + mElements + "$EndElements\n" ;
        }
    };

    //! sideset 28 has the first aNumLines of the four boundary lines of the copper cell
    std::string
    wire_mesh( const uint aNumLines )
    {
        MeshText tMesh ;
        for ( uint j = 0; j < 4; ++j )
        {
            for ( uint i = 0; i < 4; ++i )
            {
                tMesh.node( i, j );
            }
        }
        auto tNode = []( const uint i, const uint j ) -> id_t { return 1 + i + 4 * j ; };
        for ( uint j = 0; j < 3; ++j )
        {
            for ( uint i = 0; i < 3; ++i )
            {
                const id_t tBlock = i == 1 && j == 1 ? 2 : 1 ;
                tMesh.add( 2, tBlock, { tNode( i, j ), tNode( i + 1, j ), tNode( i + 1, j + 1 ) } );
                tMesh.add( 2, tBlock, { tNode( i, j ), tNode( i + 1, j + 1 ), tNode( i, j + 1 ) } );
            }
        }
        const id_t tLines[ 4 ][ 2 ] = { { tNode( 1, 1 ), tNode( 2, 1 ) }, { tNode( 2, 1 ), tNode( 2, 2 ) },
                                        { tNode( 2, 2 ), tNode( 1, 2 ) }, { tNode( 1, 2 ), tNode( 1, 1 ) } };
        for ( uint k = 0; k < aNumLines; ++k )
        {
            tMesh.add( 1, 28, { tLines[ k ][ 0 ], tLines[ k ][ 1 ] } );
        }
        tMesh.add( 15, 11, { tNode( 0, 0 ) } );
        return tMesh.text();
    }

    //! one air tetrahedron on each face of the copper one; sideset 28 has the first aNumFaces faces
    std::string
    tet_mesh( const uint aNumFaces )
    {
        MeshText tMesh ;
        tMesh.node(  1,  1,  1 );
        tMesh.node( -1, -1,  1 );
        tMesh.node( -1,  1, -1 );
        tMesh.node(  1, -1, -1 );
        tMesh.node( -1, -1, -1 );
        tMesh.node(  1,  1, -1 );
        tMesh.node(  1, -1,  1 );
        tMesh.node( -1,  1,  1 );

        // node k + 5 is opposite to node k + 1
        const id_t tFaces[ 4 ][ 3 ] = { { 2, 3, 4 }, { 1, 4, 3 }, { 1, 2, 4 }, { 1, 3, 2 } };
        tMesh.add( 4, 2, { 1, 3, 2, 4 } );
        for ( uint k = 0; k < 4; ++k )
        {
            tMesh.add( 4, 1, { tFaces[ k ][ 0 ], tFaces[ k ][ 1 ], tFaces[ k ][ 2 ], k + 5 } );
        }
        for ( uint k = 0; k < aNumFaces; ++k )
        {
            tMesh.add( 2, 28, { tFaces[ k ][ 0 ], tFaces[ k ][ 1 ], tFaces[ k ][ 2 ] } );
        }
        tMesh.add( 15, 11, { 5 } );
        return tMesh.text();
    }

    std::string
    deck( const std::string & aMeshPath, const std::string & aTopology, const std::string & aNeighbor )
    {
        return "mesh\n{\n    file : " + aMeshPath + " ;\n    unit : m ;\n}\n\n"
               "solver\n{\n    linear\n    {\n        library : mumps ;\n    }\n}\n\n"
               "materials\n{\n    copper\n    {\n        builtin : copper ;\n        RRR : 50 ;\n    }\n}\n\n"
               "homology\n{\n    algorithm : generalized pellikka ;\n}\n\n"
               "topology\n{\n    " + aNeighbor + "\n    {\n        blocks : 1 ;\n"
               + ( aNeighbor == "air" ? "" : "        material : copper ;\n" ) + "    }\n"
               "    conductor\n    {\n        blocks : 2 ;\n        material : copper ;\n    }\n" + aTopology + "}\n\n"
               "boundary conditions\n{\n    gauge\n    {\n        nodes : 11 ;\n        type : constant ;\n"
               "        amplitude : 0 ;\n    }\n}\n" ;
    }

    // the message of the failed setup, empty if it passed; a fresh directory, so that no .bfm is reused
    std::string
    setup( const std::string & aMesh, const std::string & aTopology = "", const std::string & aNeighbor = "air" )
    {
        ScratchDir tDir( "conductor_boundary" );
        WorkingDir tWorkingDir( tDir.path() );
        const std::string tMesh = tDir.write( "wire.msh", aMesh );
        const std::string tDeck = tDir.write( "input.conf", deck( tMesh, aTopology, aNeighbor ) );
        try
        {
            fem::MaxwellFactory tFactory( tDeck );
            tFactory.create_magnetic_kernel();
        }
        catch ( const std::runtime_error & aError )
        {
            return aError.what();
        }
        return "" ;
    }
}

//------------------------------------------------------------------------------

TEST( ConductorBoundary, CompleteBoundaryPasses )
{
#ifndef BELFEM_MUMPS
    GTEST_SKIP() << "the deck asks for MUMPS" ;
#endif
    if ( comm_size() != 1 ) GTEST_SKIP() << "serial-only fixture" ;

    EXPECT_EQ( setup( wire_mesh( 4 ) ), "" );
    EXPECT_EQ( setup( tet_mesh( 4 ) ), "" );
}

TEST( ConductorBoundary, MissingLinesAreRefused )
{
    if ( comm_size() != 1 ) GTEST_SKIP() << "serial-only fixture" ;

    EXPECT_NE( setup( wire_mesh( 0 ) ).find( "4 facets of conductors" ), std::string::npos );
    EXPECT_NE( setup( wire_mesh( 3 ) ).find( "1 facets of conductors" ), std::string::npos );

    for ( const char * tNeighbor : { "buffer", "ferro" } )
    {
        EXPECT_NE( setup( wire_mesh( 3 ), "", tNeighbor ).find( "1 facets of conductors" ), std::string::npos ) << tNeighbor ;
    }
}

// the three faces that are left still hold all six edges of the conductor
TEST( ConductorBoundary, OneMissingFaceIsRefused )
{
    if ( comm_size() != 1 ) GTEST_SKIP() << "serial-only fixture" ;

    EXPECT_NE( setup( tet_mesh( 3 ) ).find( "1 facets of conductors" ), std::string::npos );
}

TEST( ConductorBoundary, SidesetOfAnotherTypeIsRefused )
{
    if ( comm_size() != 1 ) GTEST_SKIP() << "serial-only fixture" ;

    const std::string tSymmetry = "    conductor symmetry\n    {\n        sideset : 28 ;\n    }\n" ;
    const std::string tMessage = setup( wire_mesh( 4 ), tSymmetry );
    EXPECT_NE( tMessage.find( "4 facets of conductors" ), std::string::npos );
    EXPECT_NE( tMessage.find( "in sideset 28 of type" ), std::string::npos );

    EXPECT_NE( setup( wire_mesh( 3 ), tSymmetry ).find( "4 facets of conductors" ), std::string::npos );
}
