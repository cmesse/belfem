/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

// see  https://gsjaardema.github.io/seacas/html/deprecated.html

#include <cstring>

#include "cl_Mesh_ExodusWriter.hpp"

#ifdef BELFEM_EXODUS
#include "netcdf.h"
#include "exodusII.h"
#endif

#include "cl_Cell.hpp"
#include "cl_StringList.hpp"
#include "cl_Mesh_Field.hpp"
#include "commtools.hpp"

namespace belfem
{
    namespace mesh
    {
//------------------------------------------------------------------------------

        ExodusWriter::ExodusWriter( Mesh * aMesh )
#ifdef BELFEM_EXODUS
          :  mMesh( aMesh )
#endif
        {

        }

//------------------------------------------------------------------------------

        void
        ExodusWriter::save( const string & aPath )
        {
#ifdef BELFEM_EXODUS
            mPath = aPath;

            this->collect_blocks();
            BELFEM_ERROR( mBlocks.size() > 0,
                          "No elements can be written to %s. Line elements of a 3D mesh are not written to Exodus files",
                          aPath.c_str() );

            uint tCount = mBlocks.size() ;
            for ( SideSet * tSideSet : mMesh->sidesets() )
            {
                if( ! tSideSet->is_hidden() )
                {
                    ++tCount ;
                }
            }
            Progressbar * tProgressbar = tCount > 100 && comm_rank() == 0
                        ? new Progressbar( tCount ) : nullptr ;
            this->populate_header();
            this->populate_node_coords();
            this->populate_element_ids();
            this->populate_blocks( tProgressbar );
            this->populate_element_connectivity();
            if( mNumSideSets > 0 )
            {
                this->populate_sidesets( tProgressbar );
            }
            this->populate_time();
            this->populate_global_variables();
            this->populate_fields();
            this->close_file();

            if( tProgressbar != nullptr )
            {
                tProgressbar->finish() ;
                delete tProgressbar ;
            }

#else
            BELFEM_ERROR( false, "Exodus is not linked in this runtime." );
#endif
        }

//------------------------------------------------------------------------------

        void
        ExodusWriter::check( const string & aRoutine )
        {
#ifdef BELFEM_EXODUS
            BELFEM_ERROR( mError == 0,
                    "Exodus call %s has thorwn an error: %d",
                    aRoutine.c_str(),
                    mError );
#endif
        }
//------------------------------------------------------------------------------
        void
        ExodusWriter::close_file()
        {
#ifdef BELFEM_EXODUS
            ex_close( mHandle );
#endif
        }

//------------------------------------------------------------------------------

#ifdef BELFEM_EXODUS
        bool
        ExodusWriter::is_written( Block * aBlock ) const
        {
            return aBlock->number_of_elements() > 0
                && ! ( mMesh->number_of_dimensions() == 3
                       && geometry_type( aBlock->element_type() ) == GeometryType::LINE );
        }
#endif

//------------------------------------------------------------------------------

        void
        ExodusWriter::collect_blocks()
        {
#ifdef BELFEM_EXODUS
            struct
            {
                inline bool
                operator()( const Block * aA, const Block * aB )
                {
                    return aA->id() < aB->id();
                }
            } opBlockId ;

            index_t tCount = 0 ;
            for ( Block * tBlock : mMesh->blocks() )
            {
                if ( this->is_written( tBlock ) )
                {
                    ++tCount ;
                }
            }

            mBlocks.set_size( tCount, nullptr );

            tCount = 0 ;
            for ( Block * tBlock : mMesh->blocks() )
            {
                if ( this->is_written( tBlock ) )
                {
                    mBlocks( tCount++ ) = tBlock ;
                }
            }

            sort( mBlocks, opBlockId );
#endif
        }

//------------------------------------------------------------------------------
        void
        ExodusWriter::populate_header()
        {
#ifdef BELFEM_EXODUS
            mCpuWordSize = sizeof( double );
            mIoWordSize = 8;

            mHandle = ex_create(
                    mPath.c_str(), /* filename path */
                    EX_CLOBBER,  /* create mode */
                    & mCpuWordSize, /* CPU float word size in bytes */
                    & mIoWordSize /* I/O float word size in bytes */
                    );

            mNumDim   = mMesh->number_of_dimensions();
            mNumNodes = mMesh->number_of_nodes();

            // exodus requires num_elem == sum over the defined blocks
            mNumElements = 0 ;
            for ( Block * tBlock : mBlocks )
            {
                mNumElements += tBlock->number_of_elements();
            }
            mNumBlocks = mBlocks.size();

            // count visible sidesets, using the same filter as populate_sidesets()
            // ( thin-shell source sidesets stay on the mesh with zero facets )
            mNumSideSets = 0 ;
            for( SideSet * tSideSet : mMesh->sidesets() )
            {
                if( ! tSideSet->is_hidden() && tSideSet->number_of_facets() > 0 )
                {
                    ++mNumSideSets ;
                }
            }

            mError = ex_put_init( mHandle,
                    "Go Buffs!",
                    mNumDim,
                    mNumNodes,
                    mNumElements,
                    mNumBlocks,
                    mNumNodeSets,
                    mNumSideSets );

            this->check( "ex_put_init");
#endif
        }

//------------------------------------------------------------------------------

        void
        ExodusWriter::populate_node_coords()
        {
#ifdef BELFEM_EXODUS
            BELFEM_ASSERT( mMesh->number_of_dimensions() == 2 ||
                          mMesh->number_of_dimensions() == 3,
                          "Number of dimensions of mesh must be 2 or 3 ( is %u ).",
                                  ( unsigned int ) mMesh->number_of_dimensions() );

            double * tCoords = ( double * ) malloc( mNumNodes * sizeof( double ) );

            index_t tCount=0;

            for( mesh::Node * tNode : mMesh->nodes() )
            {
                tCoords[ tCount++ ] = tNode->x();
            }

            mError = ex_put_coord( mHandle, tCoords, NULL, NULL );

            this->check( "ex_put_coord (x)");

            tCount = 0;

            for( mesh::Node * tNode : mMesh->nodes() )
            {
                tCoords[ tCount++ ] = tNode->y();
            }

            mError = ex_put_coord( mHandle, NULL, tCoords, NULL );

            this->check( "ex_put_coord (y)");

            if( mNumDim == 3 )
            {
                tCount=0;

                for( mesh::Node * tNode : mMesh->nodes() )
                {
                    tCoords[ tCount++ ] = tNode->z();
                }

                mError = ex_put_coord( mHandle, NULL, NULL, tCoords );

                this->check( "ex_put_coord (z)");

                StringList tLabels( 3 );
                tLabels.push( "x" );
                tLabels.push( "y" );
                tLabels.push( "z" );

                mError = ex_put_coord_names( mHandle, tLabels.data() );

                this->check( "ex_put_coord_names (xyz)");
            }
            else
            {
                StringList tLabels( 2 );
                tLabels.push( "x" );
                tLabels.push( "y" );

                mError = ex_put_coord_names( mHandle, tLabels.data() );
                this->check( "ex_put_coord_names (xy)");
            }

            free( tCoords );
#endif
        }
//------------------------------------------------------------------------------

        void
        ExodusWriter::populate_element_ids()
        {
#ifdef BELFEM_EXODUS
            int * tElementIDs = ( int * ) malloc( mNumElements * sizeof( int ) );
            int64_t tCount = 0;

            for( Block * tBlock : mBlocks )
            {
                int64_t tNumElements = tBlock->number_of_elements();

                for( int64_t e=0; e<tNumElements; ++e )
                {
                    tElementIDs[ tCount++ ] = tBlock->element( e )->id();
                }
            }
            mError = ex_put_map ( mHandle, tElementIDs );
            this->check( "ex_put_map");
            free( tElementIDs );
#endif
        }

//------------------------------------------------------------------------------

        void
        ExodusWriter::populate_blocks( Progressbar * aProgressbar )
        {
#ifdef BELFEM_EXODUS

            StringList tLabels( mBlocks.size() );

            for( Block * tBlock : mBlocks )
            {
                string tElementType= this->element_string_from_type(
                        tBlock->element( 0 )->type() );

                int tNumNodes = this->fix_num_nodes( tBlock->element_type() ) ;

                mError = ex_put_block(
                        mHandle,
                        EX_ELEM_BLOCK,
                        tBlock->id(),
                        tElementType.c_str(),
                        tBlock->number_of_elements(),
                        tNumNodes,
                        0,
                        0,
                        0);

                this->check( "ex_put_block");

                mError = ex_put_prop( mHandle,
                                      EX_ELEM_BLOCK,
                                      tBlock->id(),
                                      tBlock->label().c_str(),
                                      1);

                this->check( "ex_put_prop");

                tLabels.push( tBlock->label() );
                if ( aProgressbar != nullptr )
                {
                    aProgressbar->step() ;
                }
            }

            mError = ex_put_names(
                    mHandle,
                    EX_ELEM_BLOCK,
                    tLabels.data() );

            this->check( "ex_put_names");
#endif
        }

//------------------------------------------------------------------------------

        string
        ExodusWriter::element_string_from_type( const ElementType & aType )
        {
            switch( geometry_type( aType ) )
            {
                case( GeometryType::VERTEX ):
                {
                    return "sphere";
                }
                case( GeometryType::LINE ):
                {
                    return "beam";
                }
                case( GeometryType::TRI ):
                {
                    return mNumDim == 3 ? "trishell" : "tri";
                }
                case( GeometryType::QUAD ):
                {
                    return mNumDim == 3 ? "shell" : "quad";
                }
                case( GeometryType::TET ):
                {
                    return "tetra";
                }
                case( GeometryType::HEX ):
                {
                    return "hex";
                }
                case( GeometryType::PENTA ):
                {
                    return "wedge";
                }
                case( GeometryType::PYRA ):
                {
                    return "pyramid";
                }
                default:
                {
                    BELFEM_ERROR( false, "unknown element type" );
                    return "Unknown";
                }
            }
        }

//------------------------------------------------------------------------------

        void
        ExodusWriter::populate_element_connectivity()
        {
#ifdef BELFEM_EXODUS

            for( Block * tBlock : mBlocks )
            {
                uint tNumNodes = this->fix_num_nodes( tBlock->element_type() ) ;

                int64_t tNumElements = tBlock->number_of_elements();

                int * tConnectivity = ( int * ) malloc( tNumNodes * tNumElements * sizeof( int ) );

                int64_t tCount = 0;

                for( int64_t e=0; e<tNumElements; ++e )
                {
                    Element * tElement = tBlock->element( e );

                    for( uint k=0; k<tNumNodes; ++k )
                    {
                        tConnectivity[ tCount++ ] = tElement->node( k )->index() + 1;
                    }
                }

                mError = ex_put_conn(
                        mHandle,
                        EX_ELEM_BLOCK,
                        tBlock->id(),
                        tConnectivity, 0, 0 );

                this->check( "ex_put_conn");

                free( tConnectivity );

            }
#endif
        }

//------------------------------------------------------------------------------

        void
        ExodusWriter::populate_sidesets( Progressbar * aProgessbar )
        {
#ifdef BELFEM_EXODUS

            struct
            {
                inline bool
                operator()( const SideSet * aA, const SideSet * aB )
                {
                    return aA->id() < aB->id();
                }
            } opSideSetId ;
            
            index_t tCount = 0 ;

            for ( SideSet * tSideSet : mMesh->sidesets() )
            {
                if ( ! tSideSet->is_hidden() && tSideSet->number_of_facets() > 0 )
                {
                    ++tCount ;
                }
            }

            Cell< SideSet * > tSideSets( tCount, nullptr );
            tCount = 0 ;
            for ( SideSet * tSideSet : mMesh->sidesets() )
            {
                if ( ! tSideSet->is_hidden() && tSideSet->number_of_facets() > 0 )
                {
                    tSideSets( tCount++ ) = tSideSet ;
                }
            }

            sort( tSideSets, opSideSetId );

            // Exodus numbers elements from 1 in the order in which the blocks are written
            Cell< int > tNumbers( mMesh->number_of_elements(), 0 );
            int tNumber = 0 ;
            for ( Block * tBlock : mBlocks )
            {
                for ( Element * tElement : tBlock->elements() )
                {
                    tNumbers( tElement->index() ) = ++tNumber ;
                }
            }

            StringList tLabels( tCount );

            for( SideSet * tSideSet : tSideSets )
            {
                int64_t tNumFacets = tSideSet->number_of_facets();

                ex_put_set_param(
                        mHandle,
                        EX_SIDE_SET,
                        tSideSet->id(),
                        tNumFacets,
                        0 );

                this->check( "ex_put_set_param" );

                int * tElementIDs = ( int * ) malloc( tNumFacets * sizeof( int ));
                int * tSideSetIDs = ( int * ) malloc( tNumFacets * sizeof( int ));

                for ( int64_t i = 0; i < tNumFacets; ++i )
                {
                    Element * tMaster = tSideSet->facet_by_index( i )->master();
                    tElementIDs[ i ] = tMaster == nullptr ? 0 : tNumbers( tMaster->index() );

                    BELFEM_ERROR( tElementIDs[ i ] > 0,
                                  "sideset %lu has a facet whose element is not in the file",
                                  ( long unsigned int ) tSideSet->id() );
                }

                for ( int64_t i = 0; i < tNumFacets; ++i )
                {
                    Facet * tFacet = tSideSet->facet_by_index( i );

                    // a 2D master in a 3D file is written as a shell, whose sides 1-2 are the
                    // faces and whose edges start at 3; refused until a reader confirms that table
                    BELFEM_ERROR( mNumDim != 3 || ( geometry_type( tFacet->master()->type() ) != GeometryType::TRI
                                    && geometry_type( tFacet->master()->type() ) != GeometryType::QUAD ),
                                  "sideset %lu has a facet on a 2D element in a 3D mesh, which is written as a shell; shell side numbering is not implemented",
                                  ( long unsigned int ) tSideSet->id() );

                    tSideSetIDs[ i ] = tFacet->index_on_master() + 1;
                }

                mError = ex_put_set(
                        mHandle,
                        EX_SIDE_SET,
                        tSideSet->id(),
                        tElementIDs,
                        tSideSetIDs );

                this->check( "ex_put_set" );

                free( tElementIDs );
                free( tSideSetIDs );

                tLabels.push( tSideSet->label() );

                if( aProgessbar != nullptr )
                {
                    aProgessbar->step() ;
                }
            }

            mError = ex_put_names(
                    mHandle,
                    EX_SIDE_SET,
                    tLabels.data());

            this->check( "ex_put_names");
#endif
        }

//------------------------------------------------------------------------------

        void
        ExodusWriter::populate_fields()
        {
#ifdef BELFEM_EXODUS

            uint tNodeFieldCount = 0;
            uint tElementFieldCount = 0;

            uint tNumFields = mMesh->number_of_fields();

            // collect field labels and sort them ( exodus complains otherwise )
            Cell< string > tLabels( tNumFields, "" );
            for( uint k=0; k<tNumFields; ++k )
            {
                tLabels( k ) = mMesh->field( k )->label() ;
            }
            sort( tLabels );

            for( uint k=0; k<tNumFields; ++k )
            {
                Field * tField = mMesh->field( k );

                if( tField->write_field_to_file() )
                {
                    switch ( tField->entity_type())
                    {
                        case  EntityType::NODE  :
                        {
                            BELFEM_ASSERT( tField->data().length() == mMesh->number_of_nodes(),
                                "wrong field length for node field %s : is %lu expect %lu",
                                tField->label().c_str(), ( long unsigned int ) tField->data().length(), ( long unsigned int ) mMesh->number_of_nodes() );
                            ++tNodeFieldCount;
                            break;
                        }
                        case  EntityType::ELEMENT :
                        {
                            BELFEM_ASSERT( tField->data().length() == mMesh->number_of_elements(),
                                "wrong field length for element field %s : is %lu expect %lu",
                                tField->label().c_str(), ( long unsigned int ) tField->data().length(), ( long unsigned int ) mMesh->number_of_elements() );

                            ++tElementFieldCount;
                            break;
                        }
                        default :
                        {
                            break;
                        }
                    }
                }
            }

            Cell< mesh::Field * > tNodeFields( tNodeFieldCount, nullptr );
            Cell< mesh::Field * > tElementFields( tElementFieldCount, nullptr );

            tNodeFieldCount = 0;
            tElementFieldCount = 0;

            for( uint k=0; k<tNumFields; ++k )
            {
                mesh::Field * tField = mMesh->field( tLabels( k ) );
                if( tField->write_field_to_file() )
                {
                    switch ( tField->entity_type())
                    {
                        case ( EntityType::NODE ) :
                        {
                            tNodeFields( tNodeFieldCount++ ) = tField;
                            break;
                        }
                        case ( EntityType::ELEMENT ):
                        {
                            tElementFields( tElementFieldCount++ ) = tField;
                            break;
                        }
                        default:
                        {
                            break;
                        }
                    }
                }
            }
            this->populate_node_fields( tNodeFields );
            this->populate_element_fields( tElementFields );

            tNodeFields.clear();
            tElementFields.clear();

            mError = ex_update( mHandle );
            this->check( "ex_update");
#endif
        }

//------------------------------------------------------------------------------

        void
        ExodusWriter:: populate_time()
        {
#ifdef BELFEM_EXODUS

            mTimeValue = mMesh->time_stamp();

            /* write time value */
            mError = ex_put_time(
                    mHandle,
                    mTimeStep,
                    &mTimeValue );

            this->check( "ex_put_time" );
#endif
        }
//------------------------------------------------------------------------------
        void
        ExodusWriter::populate_global_variables()
        {
#ifdef BELFEM_EXODUS
            uint tNumGlobalVariables = mMesh->number_of_global_variables();

            if ( tNumGlobalVariables > 0 )
            {
                StringList tFieldLabels( tNumGlobalVariables );

                for( GlobalVariable * tVar : mMesh->global_variables() )
                {
                    tFieldLabels.push( tVar->label() );
                }

                /* initialize field data container */
                mError = ex_put_variable_param(
                        mHandle,
                        EX_GLOBAL,
                        tNumGlobalVariables );

                this->check( "ex_put_variable_param (global)");

                /* write names */
                mError = ex_put_variable_names(
                        mHandle,
                        EX_GLOBAL,
                        tNumGlobalVariables,
                        tFieldLabels.data() );

                this->check( "ex_put_variable_names (global)");

                /* assemble values of global variables */
                real * tGlobalVars = ( real * ) malloc( tNumGlobalVariables * sizeof( real ) );

                uint tCount = 0 ;
                for( GlobalVariable * tVar : mMesh->global_variables() )
                {
                    tGlobalVars[ tCount++ ] = tVar->value();
                }

                /* push variables */
                ex_put_var(
                        mHandle,
                        mTimeStep,
                        EX_GLOBAL,
                        1,
                        0,
                        tNumGlobalVariables,
                        tGlobalVars );

                this->check( "ex_put_var (global)");

                free( tGlobalVars );
            }
#endif
        }

//------------------------------------------------------------------------------

        void
        ExodusWriter::populate_node_fields( Cell< mesh::Field * > & aFields )
        {
#ifdef BELFEM_EXODUS
            uint tNumNodes = mMesh->number_of_nodes();
            uint tNumNodeFields = 2;

            for ( mesh::Field * tField : aFields )
            {
                if( tField->write_field_to_file() )
                {
                    ++tNumNodeFields ;
                }
            }

            int tID = 1;

            // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            // collect field names
            StringList tFieldLabels( tNumNodeFields );

            tFieldLabels.push("NodeID");
            tFieldLabels.push("NodeOwner");

            for ( mesh::Field * tField : aFields )
            {
                if( tField->write_field_to_file() )
                {
                    tFieldLabels.push( tField->label() );
                }
            }

            /*  initialize data container */
            mError = ex_put_variable_param(
                    mHandle,
                    EX_NODAL,
                    tNumNodeFields );

            this->check( "ex_put_variable_param (node)");

            /* write names */
            mError = ex_put_variable_names(
                    mHandle,
                    EX_NODAL,
                    tNumNodeFields,
                    tFieldLabels.data() );

            this->check( "ex_put_variable_param (node)");

            // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

            real * tNodeData = ( real * ) malloc( tNumNodes * sizeof( real ) );

            uint k=0;

            for( mesh::Node * tNode : mMesh->nodes() )
            {
                tNodeData[ k++ ] = ( real )  tNode->id();
            }

            /* write nodal variables */
            mError = ex_put_var(
                    mHandle,
                    mTimeStep,
                    EX_NODAL,
                    tID++,
                    1,
                    tNumNodes,
                    tNodeData );

            this->check( "ex_put_var (node IDs)");

            k = 0;
            for( mesh::Node * tNode : mMesh->nodes() )
            {
                tNodeData[ k++ ] = ( real )  tNode->owner();
            }

            /* write nodal variables */
            mError = ex_put_var(
                    mHandle,
                    mTimeStep,
                    EX_NODAL,
                    tID++,
                    1,
                    tNumNodes,
                    tNodeData );

            this->check( "ex_put_var (node owners)");

            free( tNodeData );

            for ( mesh::Field * tField : aFields )
            {
                if( tField->write_field_to_file() )
                {
                    mError = ex_put_var(
                            mHandle,
                            mTimeStep,
                            EX_NODAL,
                            tID++,
                            1,
                            mMesh->number_of_nodes(),
                            tField->data().data() );

                    this->check( "ex_put_var (node data)" );
                }
            }
#endif
        }

//------------------------------------------------------------------------------

        void
        ExodusWriter::populate_element_fields( Cell< mesh::Field * > & aFields )
        {
#ifdef BELFEM_EXODUS

            uint tNumBlocks = mBlocks.size();

            int tID = 0;

            uint tNumElementFields = 4;

            for ( mesh::Field * tField : aFields )
            {
                if( tField->write_field_to_file() )
                {
                    ++ tNumElementFields ;
                }
            }

            StringList tFieldLabels( tNumElementFields );

            tFieldLabels.push( "ElementID");
            tFieldLabels.push( "ElementOwner");
            tFieldLabels.push( "GeometryTag");
            tFieldLabels.push( "PhysicalTag");

            for ( mesh::Field * tField : aFields )
            {
                if( tField->write_field_to_file() )
                {
                    tFieldLabels.push( tField->label() );
                }
            }

            /*  initialize data container */
            mError = ex_put_variable_param(
                    mHandle,
                    EX_ELEM_BLOCK,
                    tNumElementFields );

            this->check( "ex_put_variable_param (element)");

            /* write names */
            mError = ex_put_variable_names(
                    mHandle,
                    EX_ELEM_BLOCK,
                    tNumElementFields,
                    tFieldLabels.data() );

            this->check( "ex_put_variable_names (element)");

            // create the truth table for the element fields
            uint tSize = tNumElementFields * tNumBlocks;

            int * tTruthTable = ( int * ) malloc( tSize * sizeof( int  ));

            for ( uint k = 0; k < tSize; ++k )
            {
                tTruthTable[ k ] = 1;
            }

            mError = ex_put_truth_table(
                    mHandle,
                    EX_ELEM_BLOCK,
                    tNumBlocks,
                    tNumElementFields,
                    tTruthTable );

            this->check( "ex_put_truth_table (element)");

            free( tTruthTable );

            // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            // Intrinsic Fields
            // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

            Cell< Block * > & tBlocks = mBlocks;

            for( uint k=0; k<4; ++k )
            {
                ++tID;

                for ( uint b = 0; b < tNumBlocks; ++b )
                {
                    mesh::Block * tBlock = tBlocks( b );

                    uint tNumElements = tBlock->number_of_elements();

                    real * tBlockData = ( real * ) malloc( tNumElements * sizeof( real ) );

                    switch( k )
                    {
                        case ( 0 ):
                        {
                            for ( uint e = 0; e < tNumElements; ++e )
                            {
                                tBlockData[ e ] = ( real ) tBlock->element( e )->id();
                            }
                            break;
                        }
                        case ( 1 ):
                        {
                            for ( uint e = 0; e < tNumElements; ++e )
                            {
                                tBlockData[ e ] = ( real ) tBlock->element( e )->owner();
                            }
                            break;
                        }
                        case ( 2 ):
                        {
                            for ( uint e = 0; e < tNumElements; ++e )
                            {
                                tBlockData[ e ] = ( real ) tBlock->element( e )->geometry_tag();
                            }
                            break;
                        }
                        case ( 3 ):
                        {
                            for ( uint e = 0; e < tNumElements; ++e )
                            {
                                tBlockData[ e ] = ( real ) tBlock->element( e )->physical_tag();
                            }
                            break;
                        }
                        default:
                        {
                            break;
                        }

                    }

                    mError = ex_put_var(
                            mHandle,
                            mTimeStep,
                            EX_ELEM_BLOCK,
                            tID,
                            tBlock->id(),
                            tNumElements,
                            tBlockData );

                    this->check( "ex_put_var (element, intrinsic)");

                    free( tBlockData );
                }
            }

            // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            // Other fields
            // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            for( mesh::Field * tField : aFields )
            {
                if( tField->write_field_to_file() )
                {
                    ++tID;

                    Vector< real > tData = tField->data();

                    for ( uint b = 0; b < tNumBlocks; ++b )
                    {
                        mesh::Block * tBlock = tBlocks( b );

                        uint tNumElements = tBlock->number_of_elements();

                        real * tBlockData = ( real * ) malloc( tNumElements * sizeof( real ));

                        // assemble data blockwise
                        for ( uint e = 0; e < tNumElements; ++e )
                        {
                            tBlockData[ e ] = tData( tBlock->element( e )->index() );
                        }

                        mError = ex_put_var(
                                mHandle,
                                mTimeStep,
                                EX_ELEM_BLOCK,
                                tID,
                                tBlock->id(),
                                tNumElements,
                                tBlockData );

                        this->check( "ex_put_var (element)");
                        free( tBlockData );
                    }
                }
            }

#endif
        }

//------------------------------------------------------------------------------

        int
        ExodusWriter::fix_num_nodes( const ElementType & aType )
        {
            switch( aType )
            {
                case( ElementType::QUAD16 ) :
                {
                    return 4 ;
                }
                case( ElementType::TRI15 ) :
                case( ElementType::TRI21 ) :
                {
                    return 3 ;
                }
                case( ElementType::TET20 ) :
                {
                    return 4 ;
                }
                case ( ElementType::PENTA15 ) :
                {
                    return 15 ;
                }
                case ( ElementType::PENTA18 ) :
                {
                    return 18 ;
                }
                case ( ElementType::HEX64 ) :
                {
                    return 8 ;
                }
                default:
                {
                    return number_of_nodes( aType );
                }
            }
        }

    }
}
