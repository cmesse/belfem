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

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <utility>

#include "cl_Set.hpp"
#include "cl_MaxwellFactory.hpp"
#include "fn_check_facet_orientation.hpp"
#include "fn_check_unit.hpp"
#include "meshtools.hpp"

#include "cl_CutFactory.hpp"
#include "cl_Mesh_PeriodicityFactory.hpp"
#include "cl_Mesh_Periodicity.hpp"
#include "cl_CutProcessorManual.hpp"
#include "cl_FEM_SideSet.hpp"
#include "cl_FEM_Block.hpp"
#include "cl_FEM_Calculator.hpp"
#include "cl_Curve.hpp"
#include "cl_CurveFactory.hpp"
#include "cl_IWG_MaxwellPostproc.hpp"
#include "fn_to_master_orientation.hpp"
#include "cl_FEM_Postprocessor.hpp"
#include "cl_FEM_Controller.hpp"

#include "fn_unique.hpp"
#include "fn_max.hpp"
#include "fn_combine.hpp"
#include "cl_MaterialFactory.hpp"
#include "cl_MaxwellPostprocessor.hpp"
#include "cl_Logger.hpp"
#include "cl_ThinShellFactory.hpp"
#include "fn_FEM_ghost_switch.hpp"
#include "cl_Maxwell_TMatrix.hpp"
#include "cl_MeshChecker.hpp"

#include "cl_Mesh_BfmFile.hpp"
#include "fn_is_processed_mesh.hpp"
#include "cl_Mesh_ConnectivityCalculator.hpp"
#include "cl_Queue.hpp"
#include "cl_DynamicBitset.hpp"
#include "en_DomainType.hpp"
#include "constants.hpp"
#include "fn_Graph_find_connected_partitions.hpp"
#include "fn_Graph_symrcm.hpp"
#include "fn_Mesh_symrcm_nodes.hpp"
#include "fn_mesh_config_tag.hpp"
#include "fn_coating_trace.hpp"
#include "fn_buffer_rim.hpp"
#include "fn_Graph_multibfs.hpp"
#include "op_Graph_Vertex_ID.hpp"
#include "op_Graph_Vertex_Index.hpp"

namespace belfem
{
    namespace fem {
    //------------------------------------------------------------------------------

    MaxwellFactory::MaxwellFactory( const string &aInputFile ) :
        mCommRank( comm_rank() ),
        mInputFile( new InputFile( aInputFile ) )
    {
        this->create_materials();

        Vector< uint > tIData( 3 );
        if ( mCommRank == 0 )
        {
            mMesh = this->read_mesh();

            mTopology = new mesh::Topology( mMesh );

            uint n = comm_size() - 1;
            if ( n > 0 )
            {
                mCommTable.set_size( n );
                for ( uint k = 0; k < n; ++k )
                {
                    mCommTable( k ) = k + 1;
                }
            }
            mMeshDimension = mMesh->number_of_dimensions();
            mElementOrder  = mMesh->max_element_order();
            tIData( 0 ) = mMeshDimension ;
            tIData( 1 ) = mElementOrder ;
            tIData( 2 ) = mComputeCohomologies == 1;

            comm_barrier();

            broadcast( tIData );
        }
        else
        {
            mTopology = new mesh::Topology( nullptr );

            comm_barrier();
            broadcast( tIData );

            mMeshDimension = tIData( 0 );
            mElementOrder = tIData( 1 );
            mComputeCohomologies = tIData( 2 ) == 1;

            mMesh = new Mesh( mMeshDimension, 0 );
        }
        if ( mCommRank == 0 )
        {
            this->read_domain_types();
            if ( mMesh->curves().size() == 0 )
            {
                // domain_type() accepts "curve" as well as "curves", so
                // honour both spellings here -- looking up only the plural
                // left a singular "curve { }" section silently unread
                const input::Section * tTopo = mInputFile->section( "topology" ) ;

                if ( tTopo->section_exists( "curves" ) )
                {
                    this->create_curves( tTopo->section( "curves" ) ) ;
                }
                else if ( tTopo->section_exists( "curve" ) )
                {
                    this->create_curves( tTopo->section( "curve" ) ) ;
                }
            }

            if ( ! mMesh->has_periodicity() )
            {
                if ( mInputFile->section( "topology" )->section_exists( "periodic" ) )
                {
                    this->create_periodic( mInputFile->section( "topology" )->section( "periodic" ) ) ;
                }
            }
        }

        BELFEM_ERROR(mInputFile->section_exists("boundary conditions" ),"No boundary conditions defined") ;
        if ( mInputFile->section( "boundary conditions" )->section_exists( "maxwell" ) )
        {
            mBoundaryConditionFactory = new MaxwellBoundaryConditionFactory( mInputFile->section( "boundary conditions" )->section( "maxwell" ),
                                                                                mMesh->number_of_dimensions() ) ;
        }
        else
        {
            mBoundaryConditionFactory = new MaxwellBoundaryConditionFactory( mInputFile->section( "boundary conditions" ),
                                                                                mMesh->number_of_dimensions() ) ;
        }

        BELFEM_ERROR(mInputFile->section_exists("boundary conditions" ),"No boundary conditions defined") ;

        if ( mInputFile->section_exists("initial conditions" ) )
        {
            const input::Section * tSection = mInputFile->section( "initial conditions" ) ;
            for ( uint i = 0 ; i < tSection->num_keys() ; ++i )
            {
                string tKey = tSection->key( i ) ;
                if (tKey == "t" || tKey == "temp" || tKey == "temperature" )
                {
                    string tUnitDef = tSection->get_units( tKey ) ;
                    value tValue = unit_to_si( tUnitDef );
                    BELFEM_ERROR(check_unit( tValue, "K" ),
                                "required unit for the temperature is: K");

                    gTbulk = tSection->get_value( tKey,"K" ).first ;
                }
            }
        }

        if ( mCommRank == 0 )
        {
            for ( PhysicalBoundaryCondition * tBC : mBoundaryConditionFactory->boundary_conditions() )
            {
                if ( tBC->type() == BoundaryConditionType::Background )
                {
                    for (id_t tID : tBC->domains())
                    {
                        mMesh->sideset( tID )->set_domain_type( DomainType::BackgroundField );

                        // A deck that states the background as a flux density is read as H = B/mu0,
                        // which is exact only where the permeability is mu0.
                        if ( tBC->amplitude_is_flux_density() )
                        {
                            mesh::SideSet * tSideSet = mMesh->sideset( tID );

                            for ( mesh::Facet * tFacet : tSideSet->facets() )
                            {
                                id_t tFerroBlock = gNoID ;

                                // A .bfm can carry a slave-only facet. An element with no
                                // registered block can have block ID 0. The constructor
                                // diagnostic must skip missing elements and blocks to avoid
                                // failing the run.
                                if ( tFacet->has_master()
                                    && mMesh->block_exists( tFacet->master()->block_id() )
                                    && mMesh->block( tFacet->master()->block_id() )
                                        ->domain_type() == DomainType::Ferro )
                                {
                                    tFerroBlock = tFacet->master()->block_id() ;
                                }
                                else if ( tFacet->has_slave()
                                    && mMesh->block_exists( tFacet->slave()->block_id() )
                                    && mMesh->block( tFacet->slave()->block_id() )
                                        ->domain_type() == DomainType::Ferro )
                                {
                                    tFerroBlock = tFacet->slave()->block_id() ;
                                }

                                if ( tFerroBlock != gNoID )
                                {
                                    message( InfoLevel::Default,
                                        "\n    Warning: the background condition on sideset %lu states its\n"
                                        "             amplitude as a flux density, but that sideset borders\n"
                                        "             ferro block %lu. B = mu0*H holds only outside a magnetic\n"
                                        "             material, so the imposed field strength H = B/mu0 does\n"
                                        "             NOT correspond to the requested B there. State the\n"
                                        "             amplitude in A/m if that is not what you meant.",
                                        ( long unsigned int ) tID,
                                        ( long unsigned int ) tFerroBlock );

                                    // one warning per sideset, not per facet
                                    break ;
                                }
                            }
                        }
                    }
                }
            }
        }

        mKernelParameters = new KernelParameters( mMesh );
    }

    const string &
    MaxwellFactory::mesh_path() const
    {
        return mInputFile->section( "mesh" )->get_string( "file" );
    }

    //------------------------------------------------------------------------------

    MaxwellFactory::~MaxwellFactory()
    {
        delete mInputFile;

        delete mBoundaryConditionFactory;

        delete mPeriodicFactory ;

        if ( mTopology != nullptr )
        {
            delete mTopology;
        }
        for ( mesh::SideSet *tSideSet : mTapes )
        {
            for ( mesh::Facet *tFacet : tSideSet->facets() )
            {
                delete tFacet;
            }
            delete tSideSet;
        }

        for ( Protoshell *tShell : mProtoshells )
        {
            delete tShell;
        }

        this->delete_unused_materials();

        for ( Domain *tDomain : mDomains )
        {
            delete tDomain;
        }
        if ( mOwnKernelParameters && mKernelParameters != nullptr )
        {
            delete mKernelParameters;
        }
        if ( mOwnMagneticEquation && mMagneticEquation != nullptr )
        {
            delete mMagneticEquation;
        }

        // the kernel owns the mesh once it exists
        if ( mOwnMesh && mMesh != nullptr )
        {
            delete mMesh;
            mMesh = nullptr;
        }
    }

    //------------------------------------------------------------------------------

    Mesh *
    MaxwellFactory::read_mesh()
    {
        string tMeshPath = mInputFile->section( "mesh" )->get_string(
            "file" );

        mLabel = filename( tMeshPath );
        mLabel = mLabel.substr( 0, mLabel.find_last_of( "." ) );

        if ( mesh::is_processed_mesh( tMeshPath ) )
        {
            BELFEM_ERROR( string_to_lower( filename( tMeshPath ) ) != "memdump.hdf5",
                "The mesh file must not be called memdump.hdf5, because the run writes its restart data to a file of that name." );

            mesh::BfmFile tFile( tMeshPath );

            // the deck names a processed mesh directly, so there is no .msh
            // to validate against and nothing to rebuild from -- this is the
            // "I was handed a prepared mesh" path. Warn if the settings the
            // file was built with disagree with this deck, then continue:
            // the user asked for this file explicitly
            const uint64_t tFileTag = tFile.config_tag();

            if ( tFileTag != 0
                 && tFileTag != maxwell::mesh_config_tag( *mInputFile ) )
            {
                message( InfoLevel::Default,
                         "\n    Warning: %s was built with a different mesh configuration\n"
                         "             than this input file describes; using the file as given",
                         filename( tMeshPath ).c_str() );
            }

            // the one setting the tag carries that changes the DISCRETIZATION
            // of the thin shells, not just the run: a file built with ghost
            // facets ( duplicate interface dofs ) under a deck that asks for
            // none, or the reverse, is refused rather than warned about --
            // the dof layout would silently differ from what the deck says
            {
                // a file written before the switch existed ( no line in its
                // config text ) was built by the old factory, whose flag was
                // hardcoded ON -- so "no line" means ON, not unknown, and a
                // legacy file cannot slip past this check ( audit finding )
                const string tText = tFile.config_text();
                const bool tHaveLine  = tText.find( "thinshell.ghost = " ) != string::npos ;
                const bool tFileGhost = tHaveLine ?
                    tText.find( "thinshell.ghost = on" ) != string::npos : true ;
                const bool tDeckGhost = fem::ghost_facets_requested( *mInputFile );

                // and a ghost-ON layout cannot be loaded at all -- see the
                // cache branch below for why the reload degrades it
                BELFEM_ERROR( ! tDeckGhost,
                    "%s cannot be used with the thin-shell ghost on: a reloaded mesh loses the "
                    "duplicate interface edges. Name the .msh in the deck instead.",
                    filename( tMeshPath ).c_str() );

                BELFEM_ERROR( tFileGhost == tDeckGhost,
                    "%s was built with the thin-shell ghost facets %s%s, but this deck asks for them "
                    "%s ( nonlinear magnetic { nitsche ghost penalty { eta } } ). Rebuild the file "
                    "from the .msh, or match the deck to the file.",
                    filename( tMeshPath ).c_str(),
                    tFileGhost ? "ON" : "OFF",
                    tHaveLine ? "" : " ( a file from before 2026-09-01, when ON was the only layout )",
                    tDeckGhost ? "ON" : "OFF" );
            }

            tFile.load();

            // no need to compute cohomologies for bfm meshes
            mComputeCohomologies = false;

            std::unique_ptr< Mesh > aMesh( tFile.get() );

            // the file is periodic, or the deck asks for a period. A file without the line may
            // hold shell layers that are free at the period planes
            const bool tIsPeriodic = aMesh->has_periodicity()
                || (    mInputFile->section_exists( "topology" )
                     && mInputFile->section( "topology" )->section_exists( "periodic" ) );

            BELFEM_ERROR(
                ! tIsPeriodic || aMesh->thin_shells().size() == 0
                || ( "\n" + aMesh->config_text() + "\n" ).find( "\nperiodic.thinshell = tied\n" ) != string::npos,
                "%s was built without the periodic ties of the thin shell layers. "
                "Rebuild the file from the .msh.",
                filename( tMeshPath ).c_str() );

            BELFEM_ERROR(
                ! mesh::has_buffer_layers( aMesh.get() )
                || ( "\n" + aMesh->config_text() + "\n" ).find( "\nbuffer.rim = closed\n" ) != string::npos,
                "%s was built with an open potential step at the rims of its buffer layers. "
                "Rebuild the file from the .msh.",
                filename( tMeshPath ).c_str() );

            // Buffer rim ties are valid only for the configuration used to build the mesh.
            if ( mesh::has_buffer_layers( aMesh.get() ) && tFileTag != maxwell::mesh_config_tag( *mInputFile ) )
            {
                this->report_config_difference( aMesh->config_text(), maxwell::mesh_config_text( *mInputFile ) );

                BELFEM_ERROR( false,
                    "%s has buffer layers and was built with a different mesh configuration than this "
                    "input file describes. Rebuild the file from the .msh.",
                    filename( tMeshPath ).c_str() );
            }

            mesh::check_coating( aMesh.get(), filename( tMeshPath ) );

            return aMesh.release() ;
        }

        std::filesystem::path tBfmFilePath( tMeshPath );
        tBfmFilePath.replace_extension( ".bfm" );
        mMeshPath = tBfmFilePath.string();

        Mesh * aMesh =  new Mesh( tMeshPath, 0, false, false );

        string tUnit = mInputFile->section( "mesh" )->get_string(
               "unit" );

        value tValue = unit_to_si( tUnit );
        BELFEM_ERROR(
            check_unit( tValue, "m" ),
            "need a length unit for the mesh, is: %s",
            tUnit.c_str() );

        aMesh->scale_mesh( tValue.first );

        size_t tChecksum = aMesh->checksum();

        // ... and the settings the mesh would be enriched with. The checksum
        // identifies the BASE mesh only, so it cannot see an edited deck on
        // an unchanged .msh; the tag cannot see a changed .msh. Cache reuse
        // needs both to match
        const string   tConfigText = maxwell::mesh_config_text( *mInputFile );
        const uint64_t tConfigTag  = maxwell::mesh_config_hash( tConfigText );

        // carry them along so they land in the file we are about to write
        aMesh->set_config_tag( tConfigTag, tConfigText );

        if ( std::filesystem::exists( tBfmFilePath ) )
        {
            // OK, the mesh exists, now we need to load the original mesh
            // and test the checksums
            // get the unit

            mesh::BfmFile tBfmFile( tBfmFilePath );

            // if the checksum is identical
            // we can skip the cohomology computation
            // and load the processed mesh directly
            if ( tChecksum == tBfmFile.checksum() )
            {
                const uint64_t tFileTag = tBfmFile.config_tag();

                // Rebuild when thin-shell ghost coupling is on.
                // ProtoMesh::reconstruct_edge_connectivity relinks by node pair.
                // Layer elements then share the last edge matching each pair.
                if ( tFileTag == tConfigTag && fem::ghost_facets_requested( *mInputFile ) )
                {
                    message( InfoLevel::Default,
                             "\n    %s is not reused: the thin-shell ghost is on, and a reloaded mesh\n"
                             "    loses the duplicate interface edges ( rebuilding from the .msh )",
                             filename( tBfmFilePath.string() ).c_str() );
                }
                else if ( tFileTag == tConfigTag )
                {
                    delete aMesh ;
                    tBfmFile.load();
                    mComputeCohomologies = false ;
                    std::unique_ptr< Mesh > tMesh( tBfmFile.get() );
                    mesh::check_coating( tMesh.get(), filename( tBfmFilePath.string() ) );
                    aMesh = tMesh.release();

                    message( InfoLevel::Verbose,
                             "    Reusing processed mesh %s ( base mesh and settings unchanged )",
                             filename( tBfmFilePath.string() ).c_str() );

                    // BfmFile::load() has set the mesh checker flag:
                    // we trust BFM meshes
                    return aMesh;
                }

                // the base mesh matches but the settings do not: rebuilding
                // is the only correct answer, and the user has to be told,
                // because the run is about to take much longer than usual
                if ( tFileTag == 0 )
                {
                    message( InfoLevel::Default,
                             "\n    %s predates the mesh-configuration check and is being rebuilt",
                             filename( tBfmFilePath.string() ).c_str() );
                }
                else
                {
                    message( InfoLevel::Default,
                             "\n    %s was built with a different mesh configuration and is being rebuilt",
                             filename( tBfmFilePath.string() ).c_str() );

                    this->report_config_difference(
                            tBfmFile.config_text(), tConfigText );
                }
            }
        }

        // if the BFM file doesn't exist or doesn't match
        // we need to finalize the mesh and run the cohomology computation

        if ( ! aMesh->mesh_checker_flag() )
        {
            MeshChecker tCheck( aMesh );
        }

        aMesh->unfinalize();
        aMesh->set_connectivity( Connectivity::Compute );
        aMesh->finalize();

        mComputeCohomologies = true;
        return aMesh;

    }

    void
    MaxwellFactory::report_config_difference(
            const string & aStored,
            const string & aCurrent )
    {
        // both texts are sorted, one setting per line, so a plain set
        // difference names exactly what moved
        Cell< string > tStored  = string_to_words( aStored, '\n' );
        Cell< string > tCurrent = string_to_words( aCurrent, '\n' );

        // cap the report: a wholesale topology rewrite must not bury the
        // console in a diff nobody reads
        const uint tMaxLines = 8 ;
        uint tCount = 0 ;

        for ( const string & tLine : tCurrent )
        {
            bool tFound = false ;
            for ( const string & tOther : tStored )
            {
                if ( tLine == tOther )
                {
                    tFound = true ;
                    break ;
                }
            }

            if ( ! tFound )
            {
                if ( tCount++ < tMaxLines )
                {
                    message( InfoLevel::Default, "        now : %s", tLine.c_str() );
                }
            }
        }

        for ( const string & tLine : tStored )
        {
            bool tFound = false ;
            for ( const string & tOther : tCurrent )
            {
                if ( tLine == tOther )
                {
                    tFound = true ;
                    break ;
                }
            }

            if ( ! tFound )
            {
                if ( tCount++ < tMaxLines )
                {
                    message( InfoLevel::Default, "        was : %s", tLine.c_str() );
                }
            }
        }

        if ( tCount > tMaxLines )
        {
            message( InfoLevel::Default, "        ... and %u more",
                     ( unsigned int ) ( tCount - tMaxLines ) );
        }
    }

    //------------------------------------------------------------------------------

    void
    MaxwellFactory::read_domain_types()
    {
        uint n = mInputFile->section( "topology" )->num_sections();

        mDomains.set_size( n, nullptr );
        for ( uint d = 0; d < n; ++d )
        {
            mDomains( d ) = new Domain(
                mInputFile->section( "topology" )->section( d ) );
        }

        for ( Domain * tDomain : mDomains )
        {
            if ( tDomain->is_block() )
            {
                for ( id_t tID : tDomain->group_ids() )
                {
                    mMesh->block( tID )->set_domain_type( tDomain->type() );
                }
            }
            else if (tDomain->is_sideset() )
            {
                for ( id_t tID : tDomain->group_ids() )
                {
                    mMesh->sideset( tID )->set_domain_type( tDomain->type() );
                }
            }
        }
    }

    //------------------------------------------------------------------------------

    void
    MaxwellFactory::create_curves( const input::Section * aSection )
    {
        uint n = aSection->num_keys() ;
        mesh::CurveFactory tFactory = mesh::CurveFactory( mMesh ) ;

        for ( uint i = 0; i < n; ++i )
        {
            mesh::Curve * tCurve ;
            std::string tKey = aSection->key( i ) ;
            id_t tID = std::stoi( tKey ) ;
            for ( const mesh::Curve * tOther : mCurves )
            {
                BELFEM_ERROR( tOther->id() != tID,
                    "Curve %lu is declared twice in the topology ( the key %s is the same number )",
                    ( long unsigned int ) tID, tKey.c_str() );
            }
            if (mMesh->number_of_dimensions() == 2)
            {
                Vector < id_t > aIDs ;
                aSection->get_ids( tKey, aIDs ) ;
                tCurve = tFactory.from_2d_sidesets( aIDs , tID ) ;
            }
            else
            {
                std::pair<id_t, id_t> tPair = aSection->get_intersection_ids( tKey ) ;
                tCurve = tFactory.intersect( tPair.first, tPair.second, tID ) ;
            }

            mCurves.push(tCurve) ;
            mMesh->curves().push(tCurve) ;
        }
        mMesh->curves().shrink_to_fit();
    }

    //------------------------------------------------------------------------------

    void
    MaxwellFactory::create_periodic( const input::Section * aSection )
    {

        BELFEM_ERROR( aSection->key_exists( "source" ), "Undefined source nodes for periodic" ) ;
        BELFEM_ERROR( aSection->key_exists( "target" ), "Undefined target nodes for periodic" ) ;

        Vector<id_t> tSourceIDs;
        aSection->get_ids( "source", tSourceIDs) ;

        Vector<id_t> tTargetIDs;
        aSection->get_ids( "target", tTargetIDs) ;

        BELFEM_ERROR( tSourceIDs.length() == 3, "Exactly 3 nodes must be defined on source" ) ;
        BELFEM_ERROR( tTargetIDs.length() == 3, "Exactly 3 nodes must be defined on target" ) ;

        mPeriodicFactory = new mesh::PeriodicityFactory( mMesh );

        mPeriodicFactory->set_master_plane( tSourceIDs(0), tSourceIDs(1), tSourceIDs(2) );
        mPeriodicFactory->set_slave_plane( tTargetIDs(0), tTargetIDs(1), tTargetIDs(2) );

        mPeriodicFactory->tag_periodic_sidesets();
    }

    //------------------------------------------------------------------------------

    IWG_Maxwell *
    MaxwellFactory::create_equation(
        const maxwell::Formulation aFormulation )
    {
        mFormulation = aFormulation;
        mDimensionality = mMeshDimension == 2
            ? ModelDimensionality::TwoD
            : ModelDimensionality::ThreeD;

        return new IWG_Maxwell( mFormulation, mDimensionality,
                                mElementOrder == 2, mUseEnrichment );

    }

    //------------------------------------------------------------------------------

    std::shared_ptr< Kernel >
    MaxwellFactory::create_magnetic_kernel()
    {
        mMagneticEquation = this->create_equation( mFormulation );

        if ( mComputeCohomologies )
        {
            this->create_cuts();
        }
        else
        {
            // Reproduce the type map that create_cuts() fills before enrichment.
            // Skip thin-shell layer and buffer blocks and tape and ghost sidesets without
            // reclassification.
            // synchronize_maps() is collective and supplies the type map to non-root ranks.
            mTopology->run_on_enriched_mesh() ;
            mTopology->synchronize_maps() ;

            if ( mCommRank == 0 )
            {
                this->create_block_to_material_map();

                mMagneticEquation->
                    set_abstract_nodes( mMesh->abstract_nodes() );
                mMagneticEquation->
                    set_orphaned_nodes( mMesh->orphaned_nodes() );
            }
        }

        this->create_edges_and_faces_on_mesh();
        this->create_thinshells();

        if ( mCommRank == 0 )
        {
            this->check_buffer_edges();
            this->check_terminals();
        }

        this->synch_material_map();

        comm_barrier();

        this->set_block_types_in_magnetic_equation();

        comm_barrier();

        if ( mCommRank == 0 && mMesh->has_periodicity() )
        {
            if ( ! mMesh->periodicity()->node_pairs_restored() )
            {
                mMesh->periodicity()->update() ;
                mMesh->periodicity()->set_entity_dependencies();
            }

            BELFEM_ERROR( mMesh->periodicity()->master_nodes().size() > 0,
                "the mesh is periodic but has no table of node pairs. Delete the processed mesh ( .bfm ) and run again." );
        }

        // empty for a loaded mesh, which has the ties already
        if ( mCommRank == 0 && mBufferRims.size() > 0 )
        {
            mesh::check_rims_over_period( mMesh, mBufferRims );
            const index_t tNumTies = mesh::close_buffer_rims( mMesh, mBufferRims );

            message( InfoLevel::Default,
                "    no potential step across the buffer at %lu rim nodes",
                ( long unsigned int ) tNumTies );
        }

        if ( mCommRank == 0 && mComputeCohomologies )
        {
            mMesh->flag_curved_elements();
            this->create_hanging_edges_and_facets();

            mesh::symrcm( mMesh->nodes() );

            mMesh->update_node_indices() ;
            mMesh->update_edge_indices() ;
            mMesh->update_face_indices() ;
            mMesh->update_element_indices() ;
            mMesh->update_facet_indices() ;

            // cut enrichment is currently unsupported: the bubble
            // functions in BELFEM are not the right space for it, and
            // the .bfm topology snapshot does not represent enriched
            // meshes. Refuse to cache rather than reload wrongly
            BELFEM_ERROR( ! mUseEnrichment,
                "storing a .bfm of an enriched mesh is not supported" );

            mMesh->set_buffer_rim_tag( mesh::compute_buffer_rim_tag( mMesh ) );
            mMesh->save( mMeshPath );

        }
        else if ( mCommRank == 0 )
        {
            const uint64_t tTag = mesh::compute_buffer_rim_tag( mMesh );

            BELFEM_ERROR( ! mMesh->has_rim_record() || tTag == mMesh->buffer_rim_tag(),
                "The buffer layers, the ties at their rims or the order of the conductors are not those the "
                "mesh file was built with. "
                "Delete the processed mesh ( .bfm ), or name the .msh in the input file, and run again." );

            mMesh->set_buffer_rim_tag( tTag );
        }

        comm_barrier();

        Cell< id_t > tBlocks ;
        for ( mesh::Block * tBlock : mMesh->blocks() )
        {
            switch ( tBlock->domain_type() )
            {
            case DomainType::Air :
            case DomainType::Buffer :
            case DomainType::Conductor :
            case DomainType::Ferro :
            case DomainType::ThinShell :
            {
                tBlocks.push( tBlock->id() ) ;
                break ;
            }
            default:
            {
                break ;
            }
            }
        }
        mKernelParameters->select_blocks( tBlocks );

        mMagneticKernel = std::make_shared< Kernel >( mKernelParameters );

        Mesh * tMesh = mMagneticKernel->mesh();

        mMagneticKernel->claim_parameter_ownership( true );
        mOwnKernelParameters = false ;

        // the mesh dies with the last kernel handle, after every borrower
        mMagneticKernel->claim_mesh_ownership( true );
        mOwnMesh = false ;

        mMagneticKernel->mesh()->flag_curved_elements();

        // link equation to kernel and surrender ownership
        mMagneticKernel->add_equation( mMagneticEquation );
        mOwnMagneticEquation = false ;

        mMagneticField = mMagneticKernel->create_field( mMagneticEquation );

        mMagneticField->solver_data()->use_full_force( true );

        const input::Section *tSolverSection = mInputFile->section(
            "solver" );

        // when we have thermal, we will be able to chose different settings for the thermal and the magnetic part
        const input::Section *tLinearSection = tSolverSection->
            section_exists( "linear magnetic" )
            ? tSolverSection->section( "linear magnetic" )
            : tSolverSection->section( "linear" );

        this->configure_solver( tLinearSection, mMagneticField );

        //extract the abstract node data to access it later in the controller
        mMagneticField->extract_abstract_dofs_from_mesh() ;

        for( Block * tGroup : mMagneticKernel->dofmgr()->blocks() )
        {
            switch( tMesh->block( tGroup->id() )->domain_type() )
            {
            case DomainType::Air :
            case DomainType::Buffer :
            case DomainType::Conductor :
            case DomainType::Ferro :
            case DomainType::ThinShell :
            case DomainType::LeftCoating :
            case DomainType::RightCoating :
            {
                tGroup->set_domain_type( tMesh->block( tGroup->id() )->domain_type() );
                break ;
            }
            default:
            {
                // activation mode is set automatically based on domain type
                tGroup->set_activation_mode( GroupActivationMode::Inactive ) ;
                break ;
            }
            }

        }

        for ( Group *tGroup : mMagneticKernel->dofmgr()->blocks() )
        {
            tGroup->set_domain_type( tMesh->block( tGroup->id() )->domain_type() );
        }

        for ( Group *tGroup : mMagneticKernel->dofmgr()->sidesets() )
        {
            tGroup->set_domain_type( tMesh->sideset( tGroup->id() )->domain_type() );
        }

        uint tOrder = mUseEnrichment ? ( tMesh->max_element_order() == 1 ? 5 : 13 ) : 0 ;

        if ( mUseEnrichment )
        {
            for ( Block *tBlock : mMagneticKernel->dofmgr()->blocks() )
            {
                tBlock->set_integration_order( tOrder );
            }
        }

        // deactivate all antisymmetry BCs and unwanted interface
        for( SideSet * tGroup : mMagneticKernel->dofmgr()->sidesets())
        {
            if (   tGroup->domain_type() == DomainType::AirAntiSymmetry
                || tGroup->domain_type() == DomainType::BufferAntiSymmetry
                || tGroup->domain_type() == DomainType::FerroAntiSymmetry
                || tGroup->domain_type() == DomainType::ConductorAntiSymmetry )
            {
                tGroup->set_activation_mode( GroupActivationMode::Inactive );
            }
        }

        for( SideSet * tGroup : mMagneticKernel->dofmgr()->sidesets())
        {
            switch ( tMesh->sideset( tGroup->id() )->domain_type() )
            {
            case DomainType::ConductorSymmetry :
            case DomainType::BackgroundField :
            case DomainType::EnrichedInterface :
            {
                tGroup->calculator()->set_integration_order( tOrder ) ;
                tGroup->set_domain_type( tMesh->sideset( tGroup->id() )->domain_type() );
                break;
            }
            case DomainType::AirSymmetry :
            case DomainType::BufferSymmetry :
            case DomainType::FerroSymmetry :
            {
                //Phi symmetry corresponds to a constant phi on the symmetry plane
                tGroup->impose_dirichlet( 0.0 ) ;
                break;
            }
            default:
            {
                // activation mode is set automatically based on domain type
                break;
            }
            }
        }

        mBoundaryConditionFactory->set_fields( mMagneticField );

        for ( PhysicalBoundaryCondition *tBC : mBoundaryConditionFactory->
              boundary_conditions() )
        {
            mMagneticKernel->add_boundary_condition( tBC );
        }

        bool tHaveBearing = false ;

        for ( PhysicalBoundaryCondition * tBC : mBoundaryConditionFactory->boundary_conditions() )
        {
            if ( tBC->type() == BoundaryConditionType::Bearing )
            {
                for (id_t tID : tBC->domains())
                {
                    mMagneticKernel->dofmgr()->bearing( tID )->impose_dirichlet( 0.0 );
                }
                tHaveBearing = true ;
            }
            else if ( tBC->type() == BoundaryConditionType::Gauge )
            {
                // a gauge is a bearing with a time-dependent value, fixed before the
                // free/fixed split; it does not disable the automatic pins
                for ( id_t tID : tBC->domains() )
                {
                    mMagneticKernel->dofmgr()->bearing( tID )->impose_dirichlet( 0.0 );
                }
            }
        }

        Cell< id_t > tZeroSideSets ;
        for ( const mesh::SideSet * tSideSet : tMesh->sidesets() )
        {
            if (   tSideSet->domain_type() == DomainType::AirSymmetry
                || tSideSet->domain_type() == DomainType::BufferSymmetry
                || tSideSet->domain_type() == DomainType::FerroSymmetry )
            {
                tZeroSideSets.push( tSideSet->id() );
            }
        }
        link_dirichlet_conditions( mBoundaryConditionFactory->boundary_conditions(), mMagneticKernel->dofmgr(), tZeroSideSets );

        // Preserve the mesh sideset type because it determines selection and dof tables.
        for ( PhysicalBoundaryCondition * tBC : mBoundaryConditionFactory->boundary_conditions() )
        {
            if ( tBC->type() != BoundaryConditionType::Dirichlet ) continue ;
            for ( const id_t tID : tBC->domains() )
            {
                if ( ! mMagneticKernel->dofmgr()->sideset_exists( tID ) ) continue ;
                SideSet * tGroup = mMagneticKernel->dofmgr()->sideset( tID );
                tGroup->set_domain_type( DomainType::Dirichlet );
                tGroup->set_activation_mode( GroupActivationMode::GeometryOnly );
            }
        }

        if ( ! tHaveBearing )
        {
            this->impose_autopins();

            // backwards compatibility: a .bfm written before the autopin
            // feature carries no "pinned" data, and without a bearing in
            // the deck the potential would float undetected —
            // say so instead of running silently
            if ( mMesh->autopins().size() == 0 && mCommRank == 0 )
            {
                message( InfoLevel::Default,
                    "    Warning: no bearing in the input file and no automatic gauge\n"
                    "             pins on the mesh ( .bfm written before the autopin\n"
                    "             feature? ). The magnetic potential is unpinned -\n"
                    "             delete the .bfm to recompute the pins, or set a\n"
                    "             bearing in the input file." );
            }
        }

        comm_barrier();

        mMagneticField->create_fields( mMagneticEquation );
        this->init_fields();

        // hide internal scratch fields from the output
        if ( mMagneticKernel->mesh()->field_exists( "element_rho" ) )
        {
            mMagneticKernel->mesh()->field( "element_rho" )
                ->set_write_to_file_flag( false );
        }

        this->assign_materials();

        this->create_postprocessors();

        mMagneticKernel->dofmgr()->disconnect_dofs_from_mesh();

        this->delete_unused_materials();

        // Controller::save_IV uses terminal labels, including circuit terminal pairs,
        // to write current and voltage pairs. The Exodus writer and memdump use rank 0's
        // globals, and update_global() does nothing where the variable is absent.
        // The executables load the memdump after factory construction, so an existing
        // global at this point signals a duplicate boundary condition label.
        if ( comm_rank() == 0 )
        {
            for ( PhysicalBoundaryCondition * tBC :
                  mBoundaryConditionFactory->boundary_conditions() )
            {
                // fix() writes the value of any condition to a global with its label
                BELFEM_ERROR( tBC->label() != "Q" && tBC->label() != "dotQ",
                    "a boundary condition is labelled '%s' - rename it, "
                    "the ohmic loss publishes under that name",
                    tBC->label().c_str() );

                if ( tBC->label().size() > 0 && has_block_global( tBC->type() ) )
                {
                    Mesh * tMesh = mMagneticKernel->dofmgr()->mesh() ;

                    BELFEM_ERROR( ! tMesh->global_variable_exists( tBC->label() ),
                        "duplicate boundary condition global '%s' - label the sections to disambiguate",
                        tBC->label().c_str() );

                    // the temperature global is created by Controller::save
                    // under one of these two names; a condition taking either
                    // would be overwritten at the first save
                    BELFEM_ERROR( tBC->label() != "T_max" && tBC->label() != "T_bulk",
                        "a boundary condition is labelled '%s' - rename it, "
                        "the temperature publishes under that name",
                        tBC->label().c_str() );

                    tMesh->create_global_variable( tBC->label(), tBC->value() );
                }
            }
        }

        BELFEM_ERROR( ! mMagneticKernel->dofmgr()->mesh()->global_variable_exists( "dotQ" ),
                   "duplicate mesh global 'dotQ' - label the sections to disambiguate" );

        mMagneticKernel->dofmgr()->mesh()->create_global_variable( "dotQ", 0 );

        return mMagneticKernel;

    }

//------------------------------------------------------------------------------

        std::shared_ptr< Controller >
        MaxwellFactory::create_controller()
        {
            std::shared_ptr< Controller > aControl = std::make_shared<
                Controller >( mMagneticKernel.get() );
            aControl->set_params( mInputFile->section( "solver" ) );

            mMagneticEquation->set_timestepping_method( aControl->euler_method() );

            // register the kernels for the maxwell data helpers; if a thermal
            // kernel is attached later, Controller::set_thermal_kernel relinks
            for ( Block * tBlock : mMagneticKernel->dofmgr()->blocks() )
            {
                if ( tBlock->calculator() != nullptr )
                {
                    tBlock->calculator()->link_maxwell( mMagneticKernel.get() );
                }
            }

            return aControl;
        }

//------------------------------------------------------------------------------

        Cell< PhysicalBoundaryCondition *> &
        MaxwellFactory::boundary_conditions()
        {
            return mBoundaryConditionFactory->boundary_conditions();
        }

//------------------------------------------------------------------------------

        Cell< PhysicalBoundaryCondition *>
        MaxwellFactory::current_BCs()
        {
            return mBoundaryConditionFactory->current_boundary_conditions();
        }

//------------------------------------------------------------------------------

        Mesh *
        MaxwellFactory::mesh()
        {
            return mMesh ;
        }

//------------------------------------------------------------------------------
        string
        MaxwellFactory::label() const
        {
            return mLabel ;
        }

//------------------------------------------------------------------------------

        bool
        MaxwellFactory::mu_is_mu0( const real aMu )
        {
            // a rounding allowance, not a physics budget
            constexpr real tMu0RelativeTolerance = 1e-6 ;

            return std::abs( aMu / constant::mu0 - 1.0 ) < tMu0RelativeTolerance ;
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_cuts()
        {
            if ( mCommRank == 0 )
            {
                this->read_thin_shell_data();

                mTopology->run() ;

                if ( mComputeCohomologies )
                {
                    mTopology->synchronize_maps();

                    BELFEM_ERROR( mInputFile->section_exists( "homology" ),
                                  "No homology section found in input file" );
                    const input::Section *tSection = mInputFile->section(
                        "homology" );

                    if ( tSection->key_exists( "algorithm" ) )
                    {
                        mCutAlgorithm = mesh::to_cut_algorithm(
                            tSection->get_string( "algorithm" ) );
                    }

                    BELFEM_ERROR(
                        mCutAlgorithm != mesh::CutAlgorithm::UNDEFINED,
                        "Invalid cut algorithm" );

                    this->refuse_uncoupled_conductor_facets();

                    this->fix_facet_masters();

                    // deck-signed sideset flips must run AFTER the master
                    // normalization ( which would otherwise undo them ) and
                    // BEFORE the cut / thin-shell pipeline consumes the facet
                    // windings for layer normals
                    this->flip_thin_shell_sidesets();

                    this->create_cuts_sub_master();
                    this->create_block_to_material_map();

                    mMesh->unflag_all_nodes() ;
                }

                mMagneticEquation->
                    set_abstract_nodes( mMesh->abstract_nodes() );
                mMagneticEquation->
                    set_orphaned_nodes( mMesh->orphaned_nodes() );
            }
            else
            {
                if ( mComputeCohomologies )
                {
                    mTopology->synchronize_maps();
                    this->create_cuts_sub_slave();
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_cuts_sub_master()
        {
            BELFEM_ASSERT( mCommRank == 0, "This function should only be called on rank 0" );

            mesh::CutFactory tFactory( mMesh, mTopology, mProtoshells, mCutAlgorithm,
                                                mUseEnrichment );

            tFactory.set_periodicity( mPeriodicFactory ) ;

            //Open the thin shells for cohomology purposes
            if (tFactory.create_thin_shell_cuts())
            {

                mThinShellMasterNodes = std::move(tFactory.thin_shell_master_nodes()) ;
                mThinShellSlaveNodes  = std::move( tFactory.thin_shell_slave_nodes() );
            }

            this->create_terminal_list() ;
            mMesh->set_terminal_record( this->terminal_record() );

            tFactory.set_terminals( mTerminals, mThinShellTerminalIndices ) ;

            comm_barrier();
            tFactory.run();

            this->set_block_and_sideset_names();

            comm_barrier();
        }

        void
        MaxwellFactory::set_block_and_sideset_names()
        {
            string tFormat = "%s_" + format_with_leading_zeros(
                mMesh->max_block_and_sideset_id() );

            for ( mesh::Block *tBlock : mMesh->blocks() )
            {
                if ( tBlock->domain_type() != DomainType::Default || tBlock->domain_type() == DomainType::UNDEFINED )
                {
                    string tName = string_to_lower(
                        to_string( tBlock->domain_type() ) );

                    tBlock->label() = sprint( tFormat.c_str(), tName.c_str(),
                                              ( uint ) tBlock->id() );
                }
            }
            for ( mesh::SideSet *tSideSet : mMesh->sidesets() )
            {
                if ( tSideSet->domain_type() != DomainType::Default || tSideSet->domain_type() == DomainType::UNDEFINED )
                {
                    string tName = string_to_lower(
                        to_string( tSideSet->domain_type() ) );

                    tSideSet->label() = sprint( tFormat.c_str(), tName.c_str(),
                                                ( uint ) tSideSet->id() );
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_cuts_sub_slave()
        {
            BELFEM_ASSERT( mCommRank != 0, "This function should not be called on rank 0" );

            // in this section, we only need to create and run the factory
            // on the non-root ranks so they participate in the collective
            // mesh distribution.

            mesh::CutFactory tFactory( mMesh, mTopology, mProtoshells,
                                       mesh::CutAlgorithm::UNDEFINED,
                                       mUseEnrichment );

            comm_barrier();
            tFactory.run();

            comm_barrier();
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_thinshells()
        {
            if ( mCommRank == 0 )
            {
                if ( mMesh->thin_shells().size() != 0 )
                {
                    // shells came from the .bfm: don't recreate them, but still
                    // register their layer block->material so assign_materials
                    // can resolve and label them ( mirrors the create loop below )
                    for ( mesh::ThinShell * tShell : mMesh->thin_shells() )
                    {
                        const Cell< string > & tMaterials = tShell->materials();
                        uint b = 0;
                        for ( mesh::Block * tBlock : tShell->blocks() )
                        {
                            // At build time the material decided whether a layer is a conductor or a buffer.
                            // check_buffer_edges and the tie fingerprint cover blocks that the input file retypes.
                            const string tMaterial = mMaterialBlockAssignment.key_exists( tBlock->id() ) ?
                                mMaterialBlockAssignment( tBlock->id() ) : tMaterials( b );
                            const string tName = string_to_lower( tMaterial );
                            BELFEM_ERROR( mMaterialMap.key_exists( tName ),
                                "Material %s of thin shell %s is not defined", tMaterial.c_str(), tShell->label().c_str() );
                            const bool tConducts = mMaterialMap( tName )->have( MaterialProperty::rho );
                            const DomainType tType = tBlock->domain_type();
                            BELFEM_ERROR( ( tType != DomainType::ThinShell && tType != DomainType::Buffer )
                                          || tConducts == ( tType == DomainType::ThinShell ),
                                "Layer %u of thin shell %s was meshed as a %s layer, but its material %s is %s now. "
                                "Delete the processed mesh ( .bfm ), or name the .msh in the input file, and run again.",
                                ( unsigned int ) b + 1, tShell->label().c_str(),
                                tConducts ? "buffer" : "conducting", tMaterial.c_str(),
                                tConducts ? "a conductor" : "an insulator" );

                            if ( ! mMaterialBlockAssignment.key_exists( tBlock->id() ) )
                            {
                                mMaterialBlockAssignment[ tBlock->id() ] = tMaterials( b );
                            }
                            ++b;
                        }

                        // edge-coating walls inherit the outer layer material
                        // ( mirrors the create loop below )
                        for ( mesh::Block * tBlock : tShell->side_connector_blocks() )
                        {
                            if ( ! mMaterialBlockAssignment.key_exists( tBlock->id() ) )
                            {
                                mMaterialBlockAssignment[ tBlock->id() ] = tMaterials.first();
                            }
                        }
                    }

                    comm_barrier();
                    return ;
                }
                // whether the layer interfaces get duplicate dofs and ghost
                // facets is the deck's call ( nitsche ghost penalty { eta } ),
                // read through the same helper the controller and the mesh
                // cache tag use
                const bool tGhostFacets = fem::ghost_facets_requested( *mInputFile );

                mesh::ThinShellFactory tFactory(
                    mMesh,
                    mThinShellMasterNodes,
                    mThinShellSlaveNodes,
                       & mMaterialMap,
                    tGhostFacets );

                tFactory.set_declared_curves( mCurves );

                if ( mProtoshells.size() > 0 && mMesh->has_periodicity() )
                {
                    // the cut factory unfinalized the mesh, which cleared the partners
                    mMesh->periodicity()->link_node_pairs();
                    tFactory.flag_periodic_nodes();
                }
                for ( Protoshell * tProtoshell : mProtoshells )
                {
                    mesh::ThinShell * tShell = tFactory.create( tProtoshell );

                    for ( id_t tID : tProtoshell->sidesets() )
                    {
                        mThinShellMap[ tID ] = tShell;
                    }

                    tShell->set_label( tProtoshell->label() == ""
                        ? to_string( DomainType::ThinShell )
                        : tProtoshell->label() );

                    uint b = 0;
                    const Cell< string > &tMaterials = tShell->materials();
                    for ( mesh::Block *tBlock : tShell->blocks() )
                    {
                        // b tracks the layer index, so it must advance for every
                        // block even when the assignment is already set
                        if ( ! mMaterialBlockAssignment.key_exists( tBlock->id() ) )
                        {
                            mMaterialBlockAssignment[ tBlock->id() ] = tMaterials( b );
                        }
                        ++b;
                    }

                    // edge-coating walls inherit the outer layer material:
                    // the side coating deposits in the same plating step
                    // ( top == bottom enforced in the ThinShellFactory )
                    for ( mesh::Block * tBlock : tShell->side_connector_blocks() )
                    {
                        if ( ! mMaterialBlockAssignment.key_exists( tBlock->id() ) )
                        {
                            mMaterialBlockAssignment[ tBlock->id() ] = tMaterials.first();
                        }
                    }
                }
                if ( mProtoshells.size() > 0 )
                {
                    if ( mMesh->has_periodicity() )
                    {
                        // unfinalize() clears the partners of listed nodes only. find_autopins()
                        // must see none: a free jump does not join two phi components
                        mMesh->periodicity()->link_node_pairs();
                    }
                    mMesh->unfinalize();
                    mMesh->finalize();

                    if ( mMesh->has_periodicity() )
                    {
                        tFactory.unflag_periodic_nodes();
                    }
                }
                this->find_autopins( mMesh->autopins() ) ;
                mBufferRims = tFactory.buffer_rims() ;

                if ( mProtoshells.size() > 0 )
                {
                    Cell< std::pair< id_t, id_t > > tPlanes = tFactory.rim_planes() ;
                    unique( tPlanes );
                    mMesh->set_rim_record( tPlanes, tFactory.rim_curves() );
                }

            }
            comm_barrier();
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_terminal_list()
        {
            uint tNumConditions = 0;

            //Current boundary conditions are first
            for (PhysicalBoundaryCondition * tBC : mBoundaryConditionFactory->boundary_conditions())
            {
                if (tBC->type() == BoundaryConditionType::Current )
                {
                    mTerminals.push(Cell<id_t>()) ;
                    for (id_t tID : tBC->domains())
                    {
                        mTerminals(tNumConditions).push(tID);
                    }

                    if (tBC->is_thinshell())
                    {
                        //Keeping track of the indices that correspond to thin shell in mTerminals
                        mThinShellTerminalIndices.push(tNumConditions) ;
                    }
                    tNumConditions++;
                }
            }

            //Current conditions associated with circuit then
            for (PhysicalBoundaryCondition * tBC : mBoundaryConditionFactory->boundary_conditions())
            {
                if (tBC->type() == BoundaryConditionType::CircuitCurrent )
                {
                    mTerminals.push(Cell<id_t>()) ;
                    for (id_t tID : tBC->domains())
                    {
                        mTerminals(tNumConditions).push(tID);
                    }

                    if (tBC->is_thinshell())
                    {
                        //Keeping track of the indices that correspond to thin shell in mTerminals
                        mThinShellTerminalIndices.push(tNumConditions) ;
                    }
                    tNumConditions++;
                }
            }

            //Finally, voltage conditions
            for (PhysicalBoundaryCondition * tBC : mBoundaryConditionFactory->boundary_conditions())
            {
                if (tBC->type() == BoundaryConditionType::Voltage )
                {
                    mTerminals.push(Cell<id_t>()) ;
                    for (id_t tID : tBC->domains())
                    {
                        mTerminals(tNumConditions).push(tID);
                    }

                    if (tBC->is_thinshell())
                    {
                        //Keeping track of the indices that correspond to thin shell in mTerminals
                        mThinShellTerminalIndices.push(tNumConditions) ;
                    }
                    tNumConditions++;
                }
            }

            for ( PhysicalBoundaryCondition * tBC : mBoundaryConditionFactory->boundary_conditions() )
            {
                if (tBC->type() == BoundaryConditionType::CircuitVoltage )
                {
                    mTerminals.push(Cell<id_t>()) ;
                    for (id_t tID : tBC->domains())
                    {
                        mTerminals(tNumConditions).push(tID);
                    }

                    if (tBC->is_thinshell())
                    {
                        //Keeping track of the indices that correspond to thin shell in mTerminals
                        mThinShellTerminalIndices.push(tNumConditions) ;
                    }
                    tNumConditions++;
                }
            }
        }

//------------------------------------------------------------------------------

        Cell< id_t >
        MaxwellFactory::terminal_record() const
        {
            Cell< id_t > aRecord ;
            aRecord.push( mTerminals.size() );

            for ( index_t k=0; k<mTerminals.size(); ++k )
            {
                bool tIsThinShell = false ;
                for ( const id_t tIndex : mThinShellTerminalIndices )
                {
                    tIsThinShell = tIsThinShell || tIndex == k ;
                }

                aRecord.push( tIsThinShell ? 1 : 0 );
                aRecord.push( mTerminals( k ).size() );
                for ( const id_t tID : mTerminals( k ) ) aRecord.push( tID );
            }
            return aRecord ;
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::check_buffer_edges()
        {
            const bool tHasBuffer = mesh::has_buffer_layers( mMesh );

            const string tRebuild = mComputeCohomologies ? "" :
                " Delete the processed mesh ( .bfm ), or name the .msh in the input file, and run again." ;

            if ( ! mMesh->has_rim_record() )
            {
                BELFEM_ERROR( ! tHasBuffer,
                    "the mesh file does not tell how the edges of its buffer layers were treated.%s",
                    tRebuild.c_str() );
                return ;
            }

            // The rim ties depend on the block types at build time.
            BELFEM_ERROR( mComputeCohomologies || tHasBuffer == ( mMesh->buffer_rim_tag() != 0 ),
                "The tapes in the mesh file were built %s buffer layers, and this input file gives them %s.%s",
                tHasBuffer ? "without" : "with",
                tHasBuffer ? "some" : "none",
                tRebuild.c_str() );

            // A sideset keeps its type from the mesh file unless the input file overrides it.
            // The last declaration wins, so compare the resulting types.
            Cell< id_t > tOpen ;
            for ( const auto & tPlane : mMesh->rim_planes() )
            {
                const mesh::RimEdge tThen = static_cast< mesh::RimEdge >( tPlane.second );

                // A plane with terminal curves may have any type except symmetry.
                const mesh::RimEdge tNow = mMesh->sideset_exists( tPlane.first ) ?
                    mesh::rim_edge( mMesh->sideset( tPlane.first )->domain_type() ) : mesh::RimEdge::Ignored ;

                BELFEM_ERROR( mMesh->sideset_exists( tPlane.first )
                    && ( tThen == mesh::RimEdge::Terminal ? tNow != mesh::RimEdge::Tied : tNow == tThen ),
                    "An edge of a tape with a buffer layer lies on sideset %lu. The mesh was built with "
                    "this sideset as %s, and this input file makes it %s, so other rim nodes of the "
                    "buffer would be tied.%s",
                    ( long unsigned int ) tPlane.first,
                    to_string( tThen ),
                    mMesh->sideset_exists( tPlane.first ) ? to_string( tNow ) : "nothing",
                    tRebuild.c_str() );

                if ( tThen == mesh::RimEdge::Open ) tOpen.push( tPlane.first );
            }

            // The net current in a buffer is the difference between the potential steps at its
            // two long edges. A driven tape needs both edges tied. The boundary conditions of
            // this run determine which tapes are driven, even on a loaded mesh.
            bool tHaveBulk = false ;
            for ( PhysicalBoundaryCondition * tBC : mBoundaryConditionFactory->boundary_conditions() )
            {
                if (    tBC->type() != BoundaryConditionType::Current
                     && tBC->type() != BoundaryConditionType::CircuitCurrent
                     && tBC->type() != BoundaryConditionType::Voltage
                     && tBC->type() != BoundaryConditionType::CircuitVoltage ) continue ;

                if ( ! tBC->is_thinshell() )
                {
                    tHaveBulk = true ;
                    continue ;
                }

                for ( const id_t tID : tBC->domains() )
                {
                    bool tIsKnown = false ;
                    for ( const auto & tCurve : mMesh->rim_curves() )
                    {
                        if ( tCurve.first != tID ) continue ;
                        tIsKnown = true ;

                        BELFEM_ERROR( tCurve.second == 0,
                            "A tape with a buffer layer is driven through curve %lu, but a long edge of that "
                            "tape lies on a plane that is not a symmetry plane. There, the current can bypass "
                            "the conducting layers along the buffer. Declare the plane as air symmetry, or "
                            "model the full width of the tape.",
                            ( long unsigned int ) tID );
                    }

                    // the cut of any other curve may enclose the tape with the open edge
                    BELFEM_ERROR( tIsKnown || tOpen.size() == 0,
                        "Curve %lu carries a current or a voltage and is no terminal curve of a tape, while a "
                        "long edge of a tape with a buffer layer lies on a plane that is not a symmetry plane. "
                        "The setup cannot tell whether this current reaches that tape. Drive the tapes "
                        "through their own curves.",
                        ( long unsigned int ) tID );
                }
            }

            if ( tOpen.size() == 0 ) return ;

            // We cannot tell which tapes the bulk terminal currents reach.
            if ( ! tHaveBulk ) return ;

            string tSideSets ;
            for ( const id_t tID : tOpen ) tSideSets += ( tSideSets.empty() ? "" : ", " ) + std::to_string( tID );

            message( InfoLevel::Default,
                "\n    Warning: a long edge of a tape with a buffer layer lies on a plane that is not a\n"
                "             symmetry plane ( sidesets %s ). If a current of the bulk terminals reaches\n"
                "             that tape, it can bypass the conducting layers along the buffer there.",
                tSideSets.c_str() );
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::check_terminals()
        {
            if ( mComputeCohomologies ) return ;

            this->create_terminal_list();
            if ( mTerminals.size() == 0 && ! mMesh->has_terminal_record() ) return ;

            const string tRebuild =
                "Delete the processed mesh ( .bfm or .hdf5 ), or name the .msh in the input file, and run again." ;

            // The configuration tag of the mesh includes the terminals.
            if (    ! mMesh->has_terminal_record()
                 && mMesh->config_tag() == maxwell::mesh_config_tag( *mInputFile ) ) return ;

            BELFEM_ERROR( mMesh->has_terminal_record(),
                "The mesh file does not tell which terminals it was built with. %s", tRebuild.c_str() );

            // The k-th terminal group of the run drives the k-th conductor of the build.
            BELFEM_ERROR( mMesh->terminal_record().vector_data() == this->terminal_record().vector_data(),
                "The terminals in this input file must be those the mesh was built with, in the same order. "
                "Otherwise, currents or voltages could reach the wrong conductors. %s", tRebuild.c_str() );
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::refuse_uncoupled_conductor_facets()
        {
            BELFEM_ASSERT( mCommRank == 0, "This function should only be called on rank 0" );

            constexpr index_t tStride = 6 ;
            constexpr uint8_t tSlot   = 1 ;

            const index_t tNumElements = mMesh->elements().size();

            BELFEM_ERROR( tNumElements <= ( std::numeric_limits< index_t >::max() - 63 ) / tStride,
                "Too many elements ( %lu ) to check the conductor boundaries",
                ( long unsigned int ) tNumElements );

            auto tIsCoupled = []( const DomainType aType )
            {
                return aType == DomainType::InterfaceCondAir
                    || aType == DomainType::InterfaceCondFerro
                    || aType == DomainType::ThinShell ;
            };

            DynamicBitset tCoupled( tNumElements * tStride );

            for ( mesh::SideSet * tSideSet : mMesh->sidesets() )
            {
                if ( ! tIsCoupled( tSideSet->domain_type() ) ) continue ;

                for ( mesh::Facet * tFacet : tSideSet->facets() )
                {
                    // a tape may lie on the outer boundary, an interface may not
                    BELFEM_ERROR( ( tFacet->has_master() && tFacet->has_slave() )
                                  || tSideSet->domain_type() == DomainType::ThinShell,
                        "Sideset %lu is an interface of a conductor, but its facet %lu has an element on one side only",
                        ( long unsigned int ) tSideSet->id(), ( long unsigned int ) tFacet->id() );

                    if ( tFacet->has_master() )
                    {
                        tCoupled.set( tFacet->master()->index() * tStride + tFacet->index_on_master() );
                    }
                    if ( tFacet->has_slave() )
                    {
                        tCoupled.set( tFacet->slave()->index() * tStride + tFacet->index_on_slave() );
                    }
                }
            }

            auto tIsPhi = [ this ]( const mesh::Element * aElement )
            {
                const DomainType tType = mMesh->block( aElement->block_id() )->domain_type();
                return tType == DomainType::Air || tType == DomainType::Buffer || tType == DomainType::Ferro ;
            };

            mMesh->unflag_all_nodes( tSlot );

            for ( mesh::Block * tBlock : mMesh->blocks() )
            {
                if ( tBlock->number_of_elements() == 0 || ! tIsPhi( tBlock->element( 0 ) ) ) continue ;

                for ( mesh::Element * tElement : tBlock->elements() )
                {
                    tElement->flag_nodes( tSlot );
                }
            }

            Cell< mesh::Node * > tNodes ;
            Cell< mesh::Node * > tOthers ;

            // the phi element across this facet, or nullptr; a quadrangle also holds the corners of its
            // diagonal, so facets are compared
            auto tNeighbor = [ & ]() -> mesh::Element *
            {
                for ( uint e = 0; e < tNodes( 0 )->number_of_elements(); ++e )
                {
                    mesh::Element * tElement = tNodes( 0 )->element( e );
                    if ( ! tIsPhi( tElement ) ) continue ;

                    for ( uint f = 0; f < tElement->number_of_facets(); ++f )
                    {
                        tElement->get_corner_nodes_of_facet( f, tOthers );
                        if ( tOthers.size() != tNodes.size() ) continue ;

                        if ( std::is_permutation( tNodes.begin(), tNodes.end(), tOthers.begin() ) )
                        {
                            return tElement ;
                        }
                    }
                }
                return nullptr ;
            };

            index_t         tCount    = 0 ;
            mesh::Element * tFirst    = nullptr ;
            mesh::Element * tFirstPhi = nullptr ;
            uint            tFirstFacet = 0 ;

            for ( mesh::Block * tBlock : mMesh->blocks() )
            {
                if ( tBlock->domain_type() != DomainType::Conductor ) continue ;

                for ( mesh::Element * tElement : tBlock->elements() )
                {
                    BELFEM_ERROR( tElement->number_of_facets() <= tStride,
                        "Element %lu has more than %u facets",
                        ( long unsigned int ) tElement->id(), ( unsigned int ) tStride );

                    for ( uint f = 0; f < tElement->number_of_facets(); ++f )
                    {
                        if ( tCoupled.test( tElement->index() * tStride + f ) ) continue ;

                        tElement->get_corner_nodes_of_facet( f, tNodes );

                        bool tCandidate = true ;
                        for ( mesh::Node * tNode : tNodes )
                        {
                            tCandidate = tCandidate && tNode->is_flagged( tSlot );
                        }
                        if ( ! tCandidate ) continue ;

                        mesh::Element * tPhi = tNeighbor();
                        if ( tPhi == nullptr ) continue ;

                        if ( tCount++ == 0 )
                        {
                            tFirst      = tElement ;
                            tFirstPhi   = tPhi ;
                            tFirstFacet = f ;
                        }
                    }
                }
            }

            mMesh->unflag_all_nodes( tSlot );

            if ( tCount == 0 ) return ;

            for ( mesh::SideSet * tSideSet : mMesh->sidesets() )
            {
                for ( mesh::Facet * tFacet : tSideSet->facets() )
                {
                    const bool tIsFirst =
                           ( tFacet->has_master() && tFacet->master() == tFirst && tFacet->index_on_master() == tFirstFacet )
                        || ( tFacet->has_slave()  && tFacet->slave()  == tFirst && tFacet->index_on_slave()  == tFirstFacet );

                    BELFEM_ERROR( ! tIsFirst,
                        "%lu facets of conductors would not be coupled to their neighbors. The first, on element %lu between "
                        "conductor block %lu and block %lu, is in sideset %lu of type '%s', which does not couple. Do not "
                        "give an interface sideset a type of its own in the deck.",
                        ( long unsigned int ) tCount,
                        ( long unsigned int ) tFirst->id(),
                        ( long unsigned int ) tFirst->block_id(),
                        ( long unsigned int ) tFirstPhi->block_id(),
                        ( long unsigned int ) tSideSet->id(),
                        to_string( tSideSet->domain_type() ).c_str() );
                }
            }

            BELFEM_ERROR( false,
                "%lu facets of conductors would not be coupled to their neighbors. The first, on element %lu between "
                "conductor block %lu and block %lu, has no element in the mesh file. Gmsh leaves these elements out if "
                "the .geo file has Physical groups for the blocks only: set Mesh.SaveAll = 1, or remove the groups.",
                ( long unsigned int ) tCount,
                ( long unsigned int ) tFirst->id(),
                ( long unsigned int ) tFirst->block_id(),
                ( long unsigned int ) tFirstPhi->block_id() );
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::fix_facet_masters()
        {
            BELFEM_ASSERT( mCommRank == 0, "This function should only be called on rank 0" );

            // In 2D, the thin-shell cut pipeline needs a uniform master side per tape,
            // inherited from the per-block element numbering. Selective pairwise flips
            // would break that uniformity.
            const bool tPropagate = mMesh->number_of_dimensions() == 3 ;

            bool tHaveFacetToFacet = mMesh->test_connectivity( Connectivity::FacetToFacet );

            if ( tPropagate && ! tHaveFacetToFacet )
            {
                mesh::ConnectivityCalculator tCalc( mMesh );
                tCalc.connect_facets_to_facets();
            }

            mMesh->unflag_all_facets();

            Queue< mesh::Facet * > tQueue;
            Cell< mesh::Facet * > & tFacets = mMesh->facets();

            for ( mesh::Facet * tFacet : tFacets )
            {
                if ( ! tFacet->has_slave() ) continue ;
                uint tM = static_cast< uint >( mMesh->block( tFacet->master()->block_id() )->domain_type() );
                uint tS = static_cast< uint >( mMesh->block( tFacet->slave()->block_id() )->domain_type() );

                if ( tM < tS )
                {
                    tQueue.push( tFacet );
                    tFacet->flip();
                }
                else if ( tM > tS )
                {
                    tQueue.push( tFacet );
                }
                else if ( tPropagate )
                {
                    tFacet->flag();
                }
            }

            while ( tPropagate && ! tQueue.empty() )
            {
                mesh::Facet * tFacet = tQueue.pop();

                for ( uint f=0; f<tFacet->number_of_facets(); ++f )
                {
                    mesh::Facet * tOther = tFacet->facet( f );

                    if ( ! tOther->is_flagged() ) continue;

                    tQueue.push( tOther );

                    tOther->unflag();

                    if ( mesh::check_facet_orientation( tFacet, tOther ) ) continue;
                    tOther->flip();
                }
            }

            // the flags are worklist scratch: facets with equal domain types on
            // both sides that were never reached by the queue are still flagged
            mMesh->unflag_all_facets();

            // a sideset may be reached from two sides with opposite windings
            if ( tPropagate )
            {
                this->align_thin_shell_facets();
            }

            this->check_thin_shell_facets();
            if ( tPropagate ) this->check_thin_shell_block_sides();

            if ( tPropagate && ! tHaveFacetToFacet )
            {
                for ( mesh::Facet * tFacet : tFacets )
                {
                    tFacet->reset_facet_container();
                }
                mMesh->reset_connectivity( Connectivity::FacetToFacet );
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::align_thin_shell_facets()
        {
            BELFEM_ASSERT( mCommRank == 0, "This function should only be called on rank 0" );

            // facet flags: 1 = unvisited member, 2 = opposite winding, 3 = current sideset
            mMesh->unflag_all_facets( 1 );
            mMesh->unflag_all_facets( 2 );
            mMesh->unflag_all_facets( 3 );

            Queue< mesh::Facet * > tQueue ;
            Cell< mesh::Facet * > tPatch ;

            // per patch: facets, cross-type vote, smallest facet id, and the block
            // indices of its two sides ( gNoIndex if the facets disagree )
            Cell< Cell< mesh::Facet * > > tPatches ;
            Cell< uint > tAnchored ;
            Cell< id_t > tSmallestID ;
            Cell< index_t > tMasterBlock ;
            Cell< index_t > tSlaveBlock ;

            // patch -> group of same unordered block pair; group -> reference patch
            // and size; pair key min * number_of_blocks + max -> group
            Cell< index_t > tGroup ;
            Cell< index_t > tGroupReference ;
            Cell< index_t > tGroupSize ;
            Map< luint, index_t > tGroupOfPair ;

            for ( Protoshell * tShell : mProtoshells )
            {
                const Vector< id_t > & tSideSetIDs = tShell->sidesets() ;

                for ( index_t s = 0; s < tSideSetIDs.length(); ++s )
                {
                    Cell< mesh::Facet * > & tFacets = mMesh->sideset( tSideSetIDs( s ) )->facets() ;

                    for ( mesh::Facet * tFacet : tFacets )
                    {
                        tFacet->flag( 1 );
                        tFacet->flag( 3 );
                    }

                    // the refusals below leave the flag slots clear
                    auto tUnflag = [ & ]()
                    {
                        for ( mesh::Facet * tFacet : tFacets )
                        {
                            tFacet->unflag( 1 );
                            tFacet->unflag( 2 );
                            tFacet->unflag( 3 );
                        }
                    };

                    index_t tNumFlipped = 0 ;
                    index_t tNumConflicts = 0 ;
                    index_t tNumPatches = 0 ;
                    bool tSplitVote = false ;

                    tPatches.clear() ;
                    tAnchored.clear() ;
                    tSmallestID.clear() ;
                    tMasterBlock.clear() ;
                    tSlaveBlock.clear() ;

                    for ( mesh::Facet * tSeed : tFacets )
                    {
                        if ( ! tSeed->is_flagged( 1 ) ) continue ;

                        ++tNumPatches ;
                        tPatch.clear() ;
                        tSeed->unflag( 1 );
                        tPatch.push( tSeed );
                        tQueue.push( tSeed );

                        while ( ! tQueue.empty() )
                        {
                            mesh::Facet * tFacet = tQueue.pop() ;

                            for ( uint f=0; f<tFacet->number_of_facets(); ++f )
                            {
                                mesh::Facet * tOther = tFacet->facet( f );

                                if ( ! tOther->is_flagged( 3 ) ) continue ;

                                const bool tOpposite = tFacet->is_flagged( 2 )
                                    != ! mesh::check_facet_orientation( tFacet, tOther );

                                if ( tOther->is_flagged( 1 ) )
                                {
                                    tOther->unflag( 1 );
                                    if ( tOpposite ) tOther->flag( 2 );
                                    tPatch.push( tOther );
                                    tQueue.push( tOther );
                                }
                                else if ( tOther->is_flagged( 2 ) != tOpposite )
                                {
                                    ++tNumConflicts ;
                                }
                            }
                        }

                        // cross-type facets decide the patch when present; a tie keeps the seed's winding
                        index_t tVotes[ 2 ][ 2 ] = { { 0, 0 }, { 0, 0 } };
                        for ( mesh::Facet * tFacet : tPatch )
                        {
                            const bool tCrossType = tFacet->has_slave() &&
                                mMesh->block( tFacet->master()->block_id() )->domain_type()
                             != mMesh->block( tFacet->slave()->block_id() )->domain_type() ;

                            ++tVotes[ tCrossType ? 1 : 0 ][ tFacet->is_flagged( 2 ) ? 1 : 0 ];
                        }

                        const uint tVoters = ( tVotes[ 1 ][ 0 ] + tVotes[ 1 ][ 1 ] > 0 ) ? 1 : 0 ;
                        const bool tFlipOpposite = tVotes[ tVoters ][ 0 ] >= tVotes[ tVoters ][ 1 ] ;

                        if ( tVotes[ 1 ][ 0 ] > 0 && tVotes[ 1 ][ 1 ] > 0 )
                        {
                            tSplitVote = true ;
                        }

                        for ( mesh::Facet * tFacet : tPatch )
                        {
                            if ( tFacet->is_flagged( 2 ) != tFlipOpposite ) continue ;

                            if ( ! tFacet->has_slave() )
                            {
                                tUnflag();
                                BELFEM_ERROR( false,
                                    "thin shell %s: cannot align facet %lu of sideset %lu, it has no slave element",
                                    tShell->label().c_str(),
                                    ( long unsigned int ) tFacet->id(),
                                    ( long unsigned int ) tSideSetIDs( s ) );
                            }

                            tFacet->flip();
                            ++tNumFlipped ;
                        }

                        id_t tMinID = tSeed->id() ;
                        index_t tMaster = mMesh->block( tSeed->master()->block_id() )->index() ;
                        index_t tSlave  = tSeed->has_slave() ?
                            mMesh->block( tSeed->slave()->block_id() )->index() : gNoIndex ;

                        for ( mesh::Facet * tFacet : tPatch )
                        {
                            tMinID = tFacet->id() < tMinID ? tFacet->id() : tMinID ;
                        }

                        for ( mesh::Facet * tFacet : tPatch )
                        {
                            if ( ! tFacet->has_slave()
                                || mMesh->block( tFacet->master()->block_id() )->index() != tMaster
                                || mMesh->block( tFacet->slave()->block_id() )->index() != tSlave )
                            {
                                tMaster = gNoIndex ;
                                tSlave  = gNoIndex ;
                                break ;
                            }
                        }

                        tPatches.push( tPatch );
                        tAnchored.push( tVoters );
                        tSmallestID.push( tMinID );
                        tMasterBlock.push( tMaster );
                        tSlaveBlock.push( tSlave );
                    }

                    // each inconsistent edge is seen from both of its facets
                    if ( tNumConflicts > 0 )
                    {
                        tUnflag();
                        BELFEM_ERROR( false,
                            "thin shell %s: sideset %lu is not orientable ( %lu inconsistent facet pairs ); check the mesh for non-manifold or self-crossing patches",
                            tShell->label().c_str(),
                            ( long unsigned int ) tSideSetIDs( s ),
                            ( long unsigned int ) tNumConflicts / 2 );
                    }

                    // patches with the same two blocks form a group aligned to the master block
                    // of its reference patch ( first with cross-type voters, else smallest facet id )
                    index_t tNumAligned = 0 ;
                    index_t tNumPatchesFlipped = 0 ;
                    index_t tNumUniquePair = 0 ;
                    index_t tNumMixedPair = 0 ;
                    {
                        const luint tNumBlocks = mMesh->number_of_blocks() ;

                        tGroup.clear() ;
                        tGroup.set_size( tPatches.size(), gNoIndex );
                        tGroupReference.clear() ;
                        tGroupSize.clear() ;
                        tGroupOfPair.clear() ;

                        for ( index_t p = 0; p < tPatches.size(); ++p )
                        {
                            // a patch without one pair is a group of its own
                            luint tKey = 0 ;
                            if ( tMasterBlock( p ) != gNoIndex )
                            {
                                const luint tMin = std::min( tMasterBlock( p ), tSlaveBlock( p ) );
                                const luint tMax = std::max( tMasterBlock( p ), tSlaveBlock( p ) );
                                BELFEM_ASSERT( tMax < tNumBlocks, "block index %lu out of range", ( long unsigned int ) tMax );
                                tKey = tMin * tNumBlocks + tMax ;

                                if ( tGroupOfPair.key_exists( tKey ) )
                                {
                                    tGroup( p ) = tGroupOfPair( tKey );
                                }
                            }

                            if ( tGroup( p ) == gNoIndex )
                            {
                                tGroup( p ) = tGroupReference.size() ;
                                if ( tMasterBlock( p ) != gNoIndex )
                                {
                                    tGroupOfPair[ tKey ] = tGroup( p );
                                }
                                tGroupReference.push( p );
                                tGroupSize.push( 1 );
                                continue ;
                            }

                            const index_t tG = tGroup( p );
                            const index_t tReference = tGroupReference( tG );
                            ++tGroupSize( tG );

                            if ( ( tAnchored( p ) == 1 && tAnchored( tReference ) == 0 )
                                || ( tAnchored( p ) == 0 && tAnchored( tReference ) == 0
                                  && tSmallestID( p ) < tSmallestID( tReference ) ) )
                            {
                                tGroupReference( tG ) = p ;
                            }
                        }

                        for ( index_t p = 0; p < tPatches.size(); ++p )
                        {
                            const index_t tG = tGroup( p );

                            if ( tGroupSize( tG ) == 1 )
                            {
                                if ( tMasterBlock( p ) == gNoIndex )
                                {
                                    ++tNumMixedPair ;
                                }
                                else
                                {
                                    ++tNumUniquePair ;
                                }
                                continue ;
                            }

                            const index_t tReference = tGroupReference( tG );

                            if ( tReference == p ) continue ;

                            ++tNumAligned ;

                            if ( tMasterBlock( p ) == tMasterBlock( tReference ) ) continue ;

                            for ( mesh::Facet * tFacet : tPatches( p ) )
                            {
                                tFacet->flip();
                            }
                            std::swap( tMasterBlock( p ), tSlaveBlock( p ) );
                            ++tNumPatchesFlipped ;
                        }
                    }

                    if ( tNumFlipped > 0 )
                    {
                        message( InfoLevel::Default,
                            "    thin shell %s: aligned %lu of %lu facets of sideset %lu to one orientation",
                            tShell->label().c_str(),
                            ( long unsigned int ) tNumFlipped,
                            ( long unsigned int ) tFacets.size(),
                            ( long unsigned int ) tSideSetIDs( s ) );
                    }

                    if ( tNumPatches > 1 )
                    {
                        message( InfoLevel::Default,
                            "    thin shell %s: sideset %lu falls apart into %lu patches; each took the majority winding of its own facets ( the seed's on a tie ); %lu were then aligned to the master block of a patch with the same two blocks ( %lu flipped ), %lu kept their winding because no other patch has their block pair, %lu kept their winding because their facets do not share one block pair; a deck sign flips the whole sideset",
                            tShell->label().c_str(),
                            ( long unsigned int ) tSideSetIDs( s ),
                            ( long unsigned int ) tNumPatches,
                            ( long unsigned int ) tNumAligned,
                            ( long unsigned int ) tNumPatchesFlipped,
                            ( long unsigned int ) tNumUniquePair,
                            ( long unsigned int ) tNumMixedPair );
                    }

                    if ( tSplitVote )
                    {
                        message( InfoLevel::Default,
                            "    thin shell %s: the cross-type facets of sideset %lu disagreed on which side the higher domain type lies; the vote kept the majority winding, so some of them may now have the lower type as master",
                            tShell->label().c_str(),
                            ( long unsigned int ) tSideSetIDs( s ) );
                    }

                    for ( mesh::Facet * tFacet : tFacets )
                    {
                        tFacet->unflag( 2 );
                        tFacet->unflag( 3 );
                    }
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::check_thin_shell_facets()
        {
            std::set< id_t > tSideSets ;

            for ( Protoshell * tShell : mProtoshells )
            {
                // Facets per edge. In 2D, the edge is one node id, given twice.
                std::map< std::pair< id_t, id_t >, uint > tCounts ;

                for ( const id_t tID : tShell->sidesets() )
                {
                    BELFEM_ERROR( tSideSets.insert( tID ).second,
                        "thin shell %s: sideset %lu is already used by a thin shell. List each sideset only once.",
                        tShell->label().c_str(), ( long unsigned int ) tID );

                    for ( const mesh::Facet * tFacet : mMesh->sideset( tID )->facets() )
                    {
                        BELFEM_ERROR( tFacet->has_master() && tFacet->has_slave(),
                            "thin shell %s: facet %lu of sideset %lu needs an element on both sides. "
                            "A tape on the outer boundary of the mesh is not supported.",
                            tShell->label().c_str(),
                            ( long unsigned int ) tFacet->id(),
                            ( long unsigned int ) tID );

                        const uint tNumCorners = tFacet->number_of_corner_nodes();
                        for ( uint k=0; k<tNumCorners; ++k )
                        {
                            const id_t tA = tFacet->node( k )->id();
                            const id_t tB = tNumCorners == 2 ? tA : tFacet->node( ( k + 1 ) % tNumCorners )->id();
                            BELFEM_ERROR( ++tCounts[ std::minmax( tA, tB ) ] <= 2,
                                "thin shell %s: more than two facets meet between nodes %lu and %lu. "
                                "A branching tape is not supported.",
                                tShell->label().c_str(),
                                ( long unsigned int ) tA,
                                ( long unsigned int ) tB );
                        }
                    }
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::check_thin_shell_block_sides()
        {
            BELFEM_ASSERT( mCommRank == 0, "This function should only be called on rank 0" );

            DynamicBitset tMasterBlocks( mMesh->number_of_blocks() );
            DynamicBitset tSlaveBlocks( mMesh->number_of_blocks() );

            for ( Protoshell * tShell : mProtoshells )
            {
                const Vector< id_t > & tSideSetIDs = tShell->sidesets() ;

                for ( index_t s = 0; s < tSideSetIDs.length(); ++s )
                {
                    tMasterBlocks.reset();
                    tSlaveBlocks.reset();

                    for ( mesh::Facet * tFacet : mMesh->sideset( tSideSetIDs( s ) )->facets() )
                    {
                        tMasterBlocks.set( mMesh->block( tFacet->master()->block_id() )->index() );
                        tSlaveBlocks.set( mMesh->block( tFacet->slave()->block_id() )->index() );
                    }

                    for ( mesh::Block * tBlock : mMesh->blocks() )
                    {
                        BELFEM_ERROR( ! ( tMasterBlocks.test( tBlock->index() ) && tSlaveBlocks.test( tBlock->index() ) ),
                            "thin shell %s: block %lu lies on both sides of sideset %lu; a thin shell must separate two different volume blocks. Split the volume block, not the sideset, so that each facet of the sideset has one block on each side; if the sideset genuinely lies between two different pairs of blocks, split the sideset too and give each piece its own sign in the deck",
                            tShell->label().c_str(),
                            ( long unsigned int ) tBlock->id(),
                            ( long unsigned int ) tSideSetIDs( s ) );
                    }
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_edges_and_faces_on_mesh()
        {
            if ( !mMesh->edges_exist() || !mMesh->faces_exist() )
            {
                if ( !mMesh->edges_exist() )
                {
                    mMesh->create_edges( false,
                        mTopology->groups( DomainType::Conductor ),
                                         Vector<id_t>(),
                                         false );
                }

                if ( !mMesh->faces_exist() && mMesh->max_element_order() > 1 )
                {
                    mMesh->create_faces( false,
                        mTopology->groups( DomainType::Conductor ) ,
                                         Vector<id_t>() );
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_hanging_edges_and_facets()
        {
            mMesh->unflag_all_edges();
            mMesh->unflag_all_facets( 0 );
            mMesh->unflag_all_facets( 1 );
            mMesh->unflag_all_facets( 2 );
            Cell< mesh::Node * > tMasterNodes;   // Nodes from master side (typically conducting)
            Cell< mesh::Node * > tSlaveNodes;    // Nodes from slave side (reordered to match master)
            Cell< mesh::Node * > & tSlaveNodesTemp = tMasterNodes; // Temporary reuse of tMasterNodes buffer

            // Only linear elements supported currently
            BELFEM_ERROR( mMesh->max_element_order() == 1, "Not implemented for higher order" );

            // =========================================================================
            // PART 1: Process conductor-air and conductor-ferro interfaces (sidesets)
            // =========================================================================
            for ( mesh::SideSet * tSideSet : mMesh->sidesets() )
            {
                const DomainType tType = tSideSet->domain_type();

                // Handle InterfaceCondAir or InterfaceCondFerro (HPhi only)
                // These are interfaces where H-field DOFs exist on conductor side,
                // and we need to couple them to air/ferro nodes
                if ( tType == DomainType::InterfaceCondAir ||
                    ( tType == DomainType::InterfaceCondFerro &&
                        mFormulation == maxwell::Formulation::HPhi ) )
                {
                    Cell< mesh::Facet * > &tFacets = tSideSet->facets();
                    Cell< mesh::Edge * > tEdges;

                    for ( mesh::Facet *tFacet : tFacets )
                    {
                        tFacet->compute_orientation();

                        // --- Node retrieval with proper orientation matching ---

                        // Step 1: Get slave nodes in their local element ordering
                        tFacet->slave()->get_nodes_of_facet(
                            tFacet->index_on_slave(), tSlaveNodesTemp );

                        // Step 2: Reorder slave nodes to match master facet's orientation
                        // This ensures node correspondence: tSlaveNodes[k] corresponds to tMasterNodes[k]
                        mesh::to_master_orientation(
                            tFacet, tSlaveNodesTemp, tSlaveNodes );

                        // Step 3: Get the master nodes (conducting side)
                        tFacet->master()->get_nodes_of_facet(
                            tFacet->index_on_master(), tMasterNodes );

                        // Get edges from the master side (these will become "hanging")
                        tFacet->master()->get_edges_of_facet(
                            tFacet->index_on_master(), tEdges );

                        // --- Build correspondence map: master node ID → slave node pointer ---
                        Map< id_t, mesh::Node * > tNodeMap;
                        for ( uint k = 0; k < tMasterNodes.size(); ++k )
                        {
                            // Use original() to handle periodic boundary conditions
                            tNodeMap[ tMasterNodes( k )->original()->id() ] =
                                tSlaveNodes( k );
                        }

                        // --- Create hanging edges ---
                        // Each edge on the master side gets "source" nodes from the slave side
                        for ( mesh::Edge *tEdge : tEdges )
                        {
                            if ( !tEdge->is_flagged() )  // Process each edge only once
                            {
                                // a periodic slave edge already hangs on its
                                // master-plane partner; keep that tie and let the
                                // t-matrix cascade resolve the chain to the
                                // interface nodes ( periodic wins on the slave rim )
                                if ( tEdge->number_of_sources() > 0 &&
                                     tEdge->source( 0 )->entity_type() == EntityType::EDGE )
                                {
                                    tEdge->flag();
                                    continue;
                                }

                                // Allocate storage for source nodes and their weights
                                tEdge->allocate_source_container(
                                    tEdge->number_of_nodes() );

                                for ( uint k = 0; k < tEdge->number_of_nodes(); ++k )
                                {
                                    mesh::Node * tNode = tNodeMap(
                                        tEdge->node( k )->original()->id() ); // yes, original is correct here

                                    // note: we determine the weights later in
                                    // DofData::create_dofwise_t_matrices_master()
                                    tEdge->add_source( tNode );
                                }

                                tEdge->flag();  // Mark as processed
                            }
                        }

                        tFacet->flag();  // Mark facet as processed
                    }

                    // Condensation couples the h-side to the phi-side. Deactivate
                    // InterfaceCondFerro to prevent weak-form assembly. The magnetic equation
                    // excludes InterfaceCondAir.
                    if ( tType == DomainType::InterfaceCondFerro )
                    {
                        tSideSet->set_domain_type( DomainType::Inactive );
                    }
                }
                // Deactivate ThinShell sidesets (handled separately below)
                else if ( tType == DomainType::ThinShell )
                {
                    tSideSet->set_domain_type( DomainType::Inactive );
                }
                // Deactivate InterfaceFerroAir in HPhi formulation
                else if ( tType == DomainType::InterfaceFerroAir &&
                    mFormulation == maxwell::Formulation::HPhi )
                {
                    tSideSet->set_domain_type( DomainType::Inactive );
                }
            }

            // =========================================================================
            // PART 2: Process thin-shell elements
            // =========================================================================
#ifdef DEBUG
            if ( mMesh->thin_shells().size() > 0 )
            {
                for ( mesh::Node * tNode : mMesh->nodes() )
                {
                    tNode->set_index( gNoIndex );
                }
                for ( mesh::Edge * tEdge : mMesh->edges() )
                {
                    tEdge->set_index( gNoIndex );
                }
            }
#endif
            for ( mesh::ThinShell * tShell : mMesh->thin_shells() )
            {
                Cell< mesh::Facet * > & tFacets = tShell->facets();
                if ( tFacets.size() == 0 ) continue;

                BELFEM_ERROR( tFacets( 0 )->element()->type() == ElementType::TRI3 ||
                              tFacets( 0 )->element()->type() == ElementType::LINE2,
                              "Only linear triangular elements are supported" );

                DynamicBitset tBitset( tFacets.size() );

                index_t tCount = 0 ;
                for ( mesh::Facet * tFacet : tFacets )
                {
                    tFacet->compute_orientation();
                    if ( mMesh->block( tFacet->master()->block_id() )->domain_type() == DomainType::Conductor )
                    {
                        tBitset.set( tCount );
                    }
                    ++tCount ;
                }

                EdgeWorkData tWork ;

                Cell< index_t > tIndices ;
                Cell< mesh::Element * > & tElementsBottom = tShell->blocks().first()->elements() ;
                Cell< mesh::Element * > & tElementsTop = tShell->blocks().last()->elements() ;

                // Process air-master facets first so shared conductor/air transition edges
                // resolve to phi nodes. The air path leaves conductor-interior edges untouched.
                tBitset.flip();
                tBitset.where( tIndices );

                for ( index_t k : tIndices )
                {
                    this->hang_thinshell_edges_on_nodes_bottom( tWork, tFacets( k ), tElementsBottom( k ) );
                }

                // Then process conductor-master facets (edge-based coupling).
                tBitset.flip();
                tBitset.where( tIndices );

                for ( index_t k : tIndices )
                {
                    this->hang_thinshell_edges_on_edges_bottom( tWork, tFacets( k ), tElementsBottom( k ) );
                }

                tBitset.reset();
                tCount = 0 ;
                for ( mesh::Facet * tFacet : tFacets )
                {
                    if ( mMesh->block( tFacet->slave()->block_id() )->domain_type() == DomainType::Conductor )
                    {
                        tBitset.set( tCount );
                    }
                    ++tCount ;
                }

                // Process air-slave facets FIRST (same reasoning as bottom)
                tBitset.flip();
                tBitset.where( tIndices );

                for ( index_t k : tIndices )
                {
                    this->hang_thinshell_edges_on_nodes_top( tWork, tFacets( k ), tElementsTop( k ) );
                }

                // Then conductor-slave facets
                tBitset.flip();
                tBitset.where( tIndices );

                for ( index_t k : tIndices )
                {
                    this->hang_thinshell_edges_on_edges_top( tWork, tFacets( k ), tElementsTop( k ) );
                }

            }

            // =========================================================================
            // PART 3: Higher-order facet processing (3D quadratic elements only)
            // =========================================================================
            if ( mMesh->number_of_dimensions() == 3 &&
                 mMesh->max_element_order() == 2 )
            {
                maxwell::TMatrix tTmatrix( mMesh );

                Cell< mesh::Node * > tNodes( 12, nullptr );

                for ( mesh::Facet *tFacet : mMesh->facets() )
                {
                    if ( tFacet->is_flagged() )  // Only process flagged facets from above
                    {
                        tFacet->slave()->get_nodes_of_facet(
                            tFacet->index_on_slave(), tMasterNodes );

                        mesh::to_master_orientation(
                            tFacet, tMasterNodes, tSlaveNodes );

                        tFacet->master()->get_nodes_of_facet(
                            tFacet->index_on_master(), tMasterNodes );

                        uint k = 0;
                        for ( mesh::Node *tNode : tMasterNodes )
                        {
                            tNodes( k++ ) = tNode;
                        }
                        for ( mesh::Node *tNode : tSlaveNodes )
                        {
                            tNodes( k++ ) = tNode;
                        }

                        const Vector< real > &tWeights = tTmatrix.process( tFacet );

                        tFacet->set_sources( tNodes, tWeights );
                    }
                }
            }

            const auto tCount = mesh::check_coating( mMesh, "the new mesh" );
            if ( tCount.first > 0 )
            {
                message( InfoLevel::Default,
                    "    coating walls tied to the air at %lu rim edges, %lu of them with a cut",
                    ( long unsigned int ) tCount.first, ( long unsigned int ) tCount.second );
            }

            mMesh->unflag_all_edges( );
            mMesh->unflag_all_facets( 0 );
            mMesh->unflag_all_facets( 1 );
            mMesh->unflag_all_facets( 2 );
            mMesh->update_node_indices() ;
            mMesh->update_edge_indices() ;

        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::hang_thinshell_edges_on_nodes_bottom(
            EdgeWorkData  & aWork,
            mesh::Facet   * aFacet,
            mesh::Element * aElement )
        {
            Cell< mesh::Node * > & tNodesOnThinShell = aWork.NodesOnThinShell;
            Cell< mesh::Node * > & tNodesOnVolume    = aWork.NodesOnVolume;
            Cell< mesh::Edge * > & tEdgesOnThinShell = aWork.EdgesOnThinShell;

            // The helpers use the shell's bottom-node label order, which aligns with the
            // top-facet order of the air below. The shell's get_nodes_of_facet(bottom)
            // uses clockwise order for the downward outward normal in normal_penta.
            mesh::get_bottom_nodes( aElement, tNodesOnThinShell );

            // get volume nodes (index_on_master is correct here because
            // aFacet->master() is the volume element)
            aFacet->master()->get_nodes_of_facet( aFacet->index_on_master(), tNodesOnVolume );

            uint n = aFacet->number_of_nodes();
            for ( uint k=0; k<n; ++k )
            {
                tNodesOnThinShell( k )->set_index( k );
            }

            mesh::get_bottom_edges( aElement, tEdgesOnThinShell );

            for ( mesh::Edge * tEdge : tEdgesOnThinShell )
            {
                if ( tEdge->is_flagged() ) continue ;

                // a periodic slave edge already hangs on its master-plane
                // partner ( including the pure half-cut ties from
                // match_edges ); keep that tie and let the t-matrix cascade
                // resolve it — same guard as the InterfaceCondAir pass
                if ( tEdge->number_of_sources() > 0 &&
                     tEdge->source( 0 )->entity_type() == EntityType::EDGE )
                {
                    tEdge->flag();
                    continue;
                }

                tEdge->allocate_source_container( tEdge->number_of_nodes() );

                for ( uint k=0; k<tEdge->number_of_nodes(); ++k )
                {
                    mesh::Node * tNode = tNodesOnVolume( tEdge->node( k )->index() );

                    // note: we determine the weights later in
                    // DofData::create_dofwise_t_matrices_master()
                    tEdge->add_source( tNode );
                }

                tEdge->flag();
            }

#ifdef DEBUG
            // this will provoke an error if we mess things up
            for ( uint k=0; k<n; ++k )
            {
                tNodesOnThinShell( k )->original()->set_index( gNoIndex );
            }
#endif
        }

        void
        MaxwellFactory::hang_thinshell_edges_on_nodes_top(
            EdgeWorkData  & aWork,
            mesh::Facet   * aFacet,
            mesh::Element * aElement )
        {
            Cell< mesh::Node * > & tNodesOnThinShell = aWork.NodesOnThinShell;
            Cell< mesh::Node * > & tNodesOnVolume    = aWork.NodesOnVolume;
            Cell< mesh::Node * > & tTemporaryNodes   = aWork.NodesOnThinShell;
            Cell< mesh::Edge * > & tEdgesOnThinShell = aWork.EdgesOnThinShell;

            // Step 1: Get slave nodes in local ordering
            aFacet->slave()->get_nodes_of_facet(
                aFacet->index_on_slave(), tTemporaryNodes );

            // Step 2: Reorder slave nodes to match master orientation
            mesh::to_master_orientation(
                aFacet, tTemporaryNodes, tNodesOnVolume );

            // Step 3: Get shell nodes/edges on the top layer. The helpers
            // return them in the position-wise alignment that matches
            // tNodesOnVolume (master orientation, CCW top-facet convention).
            mesh::get_top_nodes( aElement, tNodesOnThinShell );

            uint n = aFacet->number_of_nodes();
            for ( uint k=0; k<n; ++k )
            {
                tNodesOnThinShell( k )->set_index( k );
            }

            mesh::get_top_edges( aElement, tEdgesOnThinShell );

            for ( mesh::Edge * tEdge : tEdgesOnThinShell )
            {
                if ( tEdge->is_flagged() ) continue ;

                // a periodic slave edge already hangs on its master-plane
                // partner ( including the pure half-cut ties from
                // match_edges ); keep that tie and let the t-matrix cascade
                // resolve it — same guard as the InterfaceCondAir pass
                if ( tEdge->number_of_sources() > 0 &&
                     tEdge->source( 0 )->entity_type() == EntityType::EDGE )
                {
                    tEdge->flag();
                    continue;
                }

                tEdge->allocate_source_container( tEdge->number_of_nodes() );

                for ( uint k=0; k<tEdge->number_of_nodes(); ++k )
                {
                    // note: we determine the weights later in
                    // DofData::create_dofwise_t_matrices_master()
                    mesh::Node * tNode = tNodesOnVolume( tEdge->node( k )->index() );
                    tEdge->add_source( tNode );
                }

                tEdge->flag();
            }

#ifdef DEBUG
            // this will provoke an error if we mess things up
            for ( uint k=0; k<n; ++k )
            {
                tNodesOnThinShell( k )->set_index( gNoIndex );
            }
#endif
        }

        void
        MaxwellFactory::hang_thinshell_edges_on_edges_bottom(
            EdgeWorkData  & aWork,
            mesh::Facet   * aFacet,
            mesh::Element * aElement )
        {
            Cell< mesh::Node * > & tNodesOnThinShell = aWork.NodesOnThinShell;
            Cell< mesh::Node * > & tNodesOnVolume    = aWork.NodesOnVolume;
            Cell< mesh::Edge * > & tEdgesOnThinShell = aWork.EdgesOnThinShell;
            Cell< mesh::Edge * > & tEdgesOnVolume    = aWork.EdgesOnVolume;

            // Shell-side nodes/edges on the bottom layer, in the position-wise
            // alignment that matches the air-below master's top-facet ordering
            // (hides the CW/CCW asymmetry baked into get_nodes_of_facet for
            // the outward-down normal).
            mesh::get_bottom_nodes( aElement, tNodesOnThinShell );

            // get volume nodes (index_on_master is correct here because
            // aFacet->master() is the volume element)
            aFacet->master()->get_nodes_of_facet( aFacet->index_on_master(), tNodesOnVolume );

            uint n = aFacet->number_of_nodes();
            uint m = aFacet->number_of_edges();

            for ( uint k=0; k<n; ++k )
            {
                tNodesOnThinShell( k )->set_index( k );
                tNodesOnVolume( k )->set_index( k );
            }

            mesh::get_bottom_edges( aElement, tEdgesOnThinShell );

            aFacet->master()->get_edges_of_facet( aFacet->index_on_master(), tEdgesOnVolume );

            for ( uint e=0; e<m; ++e )
            {
                tEdgesOnThinShell( e )->set_index( e );
            }

            real tWeight ;

            for ( mesh::Edge * tEdge : tEdgesOnThinShell )
            {

                if ( tEdge->is_flagged() ) continue ;

                // a periodic slave edge already hangs on its master-plane
                // partner ( including the pure half-cut ties from
                // match_edges ); keep that tie and let the t-matrix cascade
                // resolve it — same guard as the InterfaceCondAir pass
                if ( tEdge->number_of_sources() > 0 &&
                     tEdge->source( 0 )->entity_type() == EntityType::EDGE )
                {
                    tEdge->flag();
                    continue;
                }

                tEdge->allocate_source_container( 1 );

                mesh::Edge * tOther = tEdgesOnVolume( tEdge->index() );

                if ( tEdge->node( 0 )->index() == tOther->node( 0 )->index() &&
                     tEdge->node( 1 )->index() == tOther->node( 1 )->index() )
                {
                    tWeight = 1.0 ;
                }
                else if ( tEdge->node( 0 )->index() == tOther->node( 1 )->index() &&
                     tEdge->node( 1 )->index() == tOther->node( 0 )->index() )
                {
                    tWeight = -1.0 ;
                }
                else
                {
                    BELFEM_ERROR( false, "Could not determine edge orientation" );
                    tWeight = BELFEM_QUIET_NAN ;
                }
                tEdge->add_source( tOther, tWeight );

                tEdge->flag();
            }
#ifdef DEBUG
            // this will provoke an error if we mess things up
            for ( uint k=0; k<n; ++k )
            {
                tNodesOnThinShell( k )->set_index( gNoIndex );
                tNodesOnVolume( k )->set_index( gNoIndex );
            }

            // this will provoke an error if we mess things up
            for ( uint e=0; e<m; ++e )
            {
                tEdgesOnThinShell( e )->set_index( gNoIndex );
            }
#endif
        }

        void
        MaxwellFactory::hang_thinshell_edges_on_edges_top(
            EdgeWorkData  & aWork,
            mesh::Facet   * aFacet,
            mesh::Element * aElement )
        {
            Cell< mesh::Node * > & tNodesOnThinShell = aWork.NodesOnThinShell;
            Cell< mesh::Node * > & tNodesOnVolume    = aWork.NodesOnVolume;
            Cell< mesh::Node * > & tTemporaryNodes   = aWork.NodesOnThinShell;
            Cell< mesh::Edge * > & tEdgesOnThinShell = aWork.EdgesOnThinShell;
            Cell< mesh::Edge * > & tEdgesOnVolume    = aWork.EdgesOnVolume;
            Cell< mesh::Edge * > & tTemporaryEdges   = aWork.EdgesOnThinShell;

            uint n = aFacet->number_of_nodes();
            uint m = aFacet->number_of_edges();

            // Step 1: Get slave nodes in local ordering
            aFacet->slave()->get_nodes_of_facet(
                aFacet->index_on_slave(), tTemporaryNodes );

            // Step 2: Reorder slave nodes to match master orientation
            mesh::to_master_orientation(
                aFacet, tTemporaryNodes, tNodesOnVolume );

            // Step 3: Get shell nodes on the top layer (position-wise aligned
            // with tNodesOnVolume in master orientation).
            mesh::get_top_nodes( aElement, tNodesOnThinShell );

            for ( uint k=0; k<n; ++k )
            {
                tNodesOnThinShell( k )->set_index( k );
                tNodesOnVolume( k )->set_index( k );
            }

            aFacet->slave()->get_edges_of_facet( aFacet->index_on_slave(), tTemporaryEdges );
            to_master_orientation( aFacet, tTemporaryEdges, tEdgesOnVolume );

            mesh::get_top_edges( aElement, tEdgesOnThinShell );

            for ( uint e=0; e<m; ++e )
            {
                tEdgesOnThinShell( e )->set_index( e );
            }

            real tWeight = 0.0 ;

            for ( mesh::Edge * tEdge : tEdgesOnThinShell )
            {
                if ( tEdge->is_flagged() ) continue ;

                // a periodic slave edge already hangs on its master-plane
                // partner ( including the pure half-cut ties from
                // match_edges ); keep that tie and let the t-matrix cascade
                // resolve it — same guard as the InterfaceCondAir pass
                if ( tEdge->number_of_sources() > 0 &&
                     tEdge->source( 0 )->entity_type() == EntityType::EDGE )
                {
                    tEdge->flag();
                    continue;
                }

                tEdge->allocate_source_container( 1 );

                mesh::Edge * tOther = tEdgesOnVolume( tEdge->index() );

                if ( tEdge->node( 0 )->index() == tOther->node( 0 )->index() &&
                     tEdge->node( 1 )->index() == tOther->node( 1 )->index() )
                {
                    tWeight = 1.0 ;
                }
                else if ( tEdge->node( 0 )->index() == tOther->node( 1 )->index() &&
                          tEdge->node( 1 )->index() == tOther->node( 0 )->index() )
                {
                    tWeight = -1.0 ;
                }
                else
                {
                    BELFEM_ERROR( false, "Could not determine edge orientation" );
                    tWeight = BELFEM_QUIET_NAN ;
                }
                tEdge->add_source( tOther, tWeight );
                tEdge->flag();

            }

#ifdef DEBUG
            // this will provoke an error if we mess things up
            for ( uint k=0; k<n; ++k )
            {
                tNodesOnThinShell( k )->set_index( gNoIndex );
                tNodesOnVolume( k )->set_index( gNoIndex );
            }

            // this will provoke an error if we mess things up
            for ( uint e=0; e<m; ++e )
            {
                tEdgesOnThinShell( e )->set_index( gNoIndex );
            }
#endif
        }

        void
        MaxwellFactory::set_block_types_in_magnetic_equation()
        {
            // Coil blocks are magnetically inert by design. They have no material, and the
            // FieldList's Coil degree-of-freedom list is empty. Coating blocks belong in
            // the equation even though create_magnetic_kernel omits them from its filter.
            index_t tNumBlocks = 0;
            for ( mesh::Block *tBlock : mMesh->blocks() )
            {
                if ( tBlock->domain_type() != DomainType::Coil )
                {
                    ++tNumBlocks;
                }
            }

            Vector< id_t > tIDs( tNumBlocks );
            Cell< DomainType > tTypes( tNumBlocks,
                                       DomainType::UNDEFINED );

            index_t tCount = 0;

            for ( mesh::Block *tBlock : mMesh->blocks() )
            {
                if ( tBlock->domain_type() == DomainType::Coil )
                {
                    continue;
                }
                tIDs( tCount ) = tBlock->id();
                tTypes( tCount++ ) = tBlock->domain_type();
            }
            mMagneticEquation->set_blocks( tIDs, tTypes );

            for ( uint s = 0; s < 2; ++s )
            {
                tCount = 0;
                for ( mesh::SideSet * tSideset : mMesh->sidesets() )
                {
                    switch ( tSideset->domain_type() )
                    {
                        case DomainType::AirPeriodic :
                        case DomainType::AirSymmetry :
                        case DomainType::BackgroundField :
                        case DomainType::AirAntiSymmetry :
                        case DomainType::BufferPeriodic :
                        case DomainType::BufferSymmetry :
                        case DomainType::BufferAntiSymmetry :
                        case DomainType::ConductorPeriodic :
                        case DomainType::ConductorSymmetry :
                        case DomainType::ConductorAntiSymmetry :
                        case DomainType::FerroPeriodic :
                        case DomainType::FerroSymmetry :
                        case DomainType::FerroAntiSymmetry :
                        case DomainType::InterfaceCondFerro :
                        case DomainType::InterfaceFerroAir :
                        case DomainType::ThinShell :
                        case DomainType::GeometryOnly :
                        case DomainType::Ghost :
                        {
                            if( s == 1 )
                            {
                                tIDs( tCount ) = tSideset->id();
                                tTypes( tCount ) = tSideset->domain_type();
                            }
                            ++tCount ;
                            break;
                        }
                        default:
                        {
                            // pass
                        }
                    }
                }

                if( s == 0 )
                {
                    tIDs.set_size( tCount );
                    tTypes.set_size( tCount, DomainType::UNDEFINED );
                }
            }

            mMagneticEquation->set_sidesets( tIDs, tTypes );
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_postprocessors()
        {
            if ( mCommRank == 0 )
            {
                mMesh->unflag_all_nodes();

                const Vector< id_t > & tAirBlocks = mTopology->groups( DomainType::Air );

                for ( id_t tID : tAirBlocks )
                {
                    mMesh->block( tID )->flag_nodes();
                }

                // Buffer blocks use the same scalar-phi DOFs as Air and
                // need their nodes flagged for hanging-node detection.
                const Vector< id_t > & tBufferBlocks = mTopology->groups( DomainType::Buffer );
                for ( id_t tID : tBufferBlocks )
                {
                    mMesh->block( tID )->flag_nodes();
                }

                if ( mFormulation == maxwell::Formulation::HPhi )
                {
                    const Vector< id_t > & tFerroBlocks = mTopology->groups( DomainType::Ferro );

                    for ( id_t tID : tFerroBlocks )
                    {
                        mMesh->block( tID )->flag_nodes();
                    }
                }
                Vector< real > tCoeffs;
                Cell< mesh::Node * > tSources;

                for ( mesh::Node *tNode : mMesh->nodes() )
                {
                    if ( tNode->is_hanging() )
                    {
                        uint tCount = 0;

                        for ( uint s = 0; s < tNode->number_of_sources(); ++s )
                        {
                            if (    tNode->source( s )->is_flagged()
                                 && tNode->source( s )->entity_type() == EntityType::NODE )
                            {
                                ++tCount;
                            }
                        }
                        if ( tCount < tNode->number_of_sources() ) mMesh->mark_node_ties_removed();

                        tCoeffs.set_size( tCount );
                        tSources.set_size( tCount, nullptr );
                        tCount = 0;

                        for ( uint s = 0; s < tNode->number_of_sources(); ++s )
                        {
                            if (    tNode->source( s )->is_flagged()
                                 && tNode->source( s )->entity_type() == EntityType::NODE )
                            {
                                tSources( tCount ) = reinterpret_cast<
                                    mesh::Node * >( tNode->source( s ) );
                                tCoeffs( tCount++ ) = tNode->weight( s );
                            }
                        }

                        tNode->reset_source_container();
                        tNode->set_sources( tSources, tCoeffs );
                    }
                }
            }

            comm_barrier();

            const Vector< id_t > & tFerroBlocks = mTopology->groups( DomainType::Ferro );
            const Vector< id_t > & tCondBlocks = mTopology->groups( DomainType::Conductor );

            // removes connections at interface
            if ( tFerroBlocks.length() > 0 )
            {
                mMesh->unflag_all_nodes();
                for ( id_t tID : tFerroBlocks )
                {
                    if ( mMesh->block_exists( tID ) )
                    {
                        mMesh->block( tID )->flag_nodes();
                    }
                }
                for ( mesh::Node *tNode : mMesh->nodes() )
                {
                    if ( tNode->is_flagged() && tNode->is_hanging() )
                    {
                        mMesh->mark_node_ties_removed();
                        tNode->reset_source_container();
                    }
                }
            }

            // the postprocessor constructor requires the fields existing

            Mesh * tMesh = mMagneticKernel->mesh();

            if ( !tMesh->field_exists( "Hx" ) )
                tMesh->create_field( "Hx" );
            if ( !tMesh->field_exists( "Hy" ) )
                tMesh->create_field( "Hy" );
            if ( tMesh->number_of_dimensions() == 3 && !tMesh->field_exists(
                "Hz" ) )
                tMesh->create_field( "Hz" );
            if ( !tMesh->field_exists( "Bx" ) )
                tMesh->create_field( "Bx" );
            if ( !tMesh->field_exists( "By" ) )
                tMesh->create_field( "By" );
            if ( tMesh->number_of_dimensions() == 3 && !tMesh->field_exists(
                "Bz" ) )
                tMesh->create_field( "Bz" );

            // note, this class also works, but the one above should be faster
            mMagneticField->postprocessors().push(
                       new MaxwellPostprocessor(
                           mMagneticKernel.get(),
                           mTopology->block_map(),
                           mMaterialBlockAssignment,
                           MaxwellPostprocessorType::Air ) );

            if ( tFerroBlocks.length() > 0 )
            {
                if ( mFormulation == maxwell::Formulation::HPhi )
                {
                    mMagneticField->postprocessors().push(
                        new MaxwellPostprocessor(
                            mMagneticKernel.get(),
                            mTopology->block_map(),
                            mMaterialBlockAssignment,
                            MaxwellPostprocessorType::Ferro ) );

                }
            }

            // the thin shell blocks are not part of the topology.
            // we must collect them manually
            Vector< id_t > tThinShellBlocks;
            Vector< id_t > tThinShellTypes;

            // the edge coating walls ride along with their TRUE domain types
            // ( Left/RightCoating ): the types must travel explicitly since
            // non-root ranks rebuild ThinShells without the connector record
            Vector< id_t > tCoatingBlocks;
            Vector< id_t > tCoatingTypes;

            if ( mCommRank == 0 )
            {
                index_t tCount = 0 ;
                index_t tCountC = 0 ;

                for ( mesh::ThinShell * tShell : mMesh->thin_shells() )
                {
                    tCount += tShell->blocks().size() ;
                    tCountC += tShell->side_connector_blocks().size() ;
                }
                tThinShellBlocks.set_size( tCount );
                tThinShellTypes.set_size( tCount );
                tCoatingBlocks.set_size( tCountC );
                tCoatingTypes.set_size( tCountC );
                tCount = 0 ;
                tCountC = 0 ;
                for ( mesh::ThinShell * tShell : mMesh->thin_shells() )
                {
                    for ( mesh::Block * tBlock : tShell->blocks() )
                    {
                        tThinShellBlocks( tCount ) = tBlock->id() ;
                        tThinShellTypes( tCount++ ) = static_cast< id_t >( tBlock->domain_type() );
                    }
                    for ( mesh::Block * tBlock : tShell->side_connector_blocks() )
                    {
                        tCoatingBlocks( tCountC ) = tBlock->id() ;
                        tCoatingTypes( tCountC++ ) =
                            static_cast< id_t >( tBlock->domain_type() );
                    }
                }
            }

            broadcast( tThinShellBlocks );
            broadcast( tThinShellTypes );
            broadcast( tCoatingBlocks );
            broadcast( tCoatingTypes );

            // The walls get their OWN map and their own postprocessor pass:
            // a Postprocessor instance is single-element-type by construction
            // ( compute_node_matrices sizes the patch matrices once from
            // mElementType ), so PENTA6TS layers and HEX8TB walls must never
            // share an instance
            Map< id_t, DomainType > tThinShellMap ;
            for ( index_t k=0; k<tThinShellBlocks.length(); ++k )
            {
                tThinShellMap[ tThinShellBlocks( k ) ] =
                    static_cast< DomainType >( tThinShellTypes( k ) );
            }

            Map< id_t, DomainType > tCoatingMap ;
            for ( index_t k=0; k<tCoatingBlocks.length(); ++k )
            {
                tCoatingMap[ tCoatingBlocks( k ) ] =
                    static_cast< DomainType >( tCoatingTypes( k ) );
            }

            // s = 0 : volume conductors, s = 1 : thin shell layers,
            // s = 2 : edge coating walls ( separate instance, see above )
            for ( uint s = 0; s < 3; ++s )
            {
                const Vector < id_t > & tIDs = s==0 ? tCondBlocks :
                                               s==1 ? tThinShellBlocks : tCoatingBlocks ;
                MaxwellPostprocessorType tC = s==0 ? MaxwellPostprocessorType::Conductor :
                                              s==1 ? MaxwellPostprocessorType::ThinShellConductor :
                                                     MaxwellPostprocessorType::SideConnector ;
                // walls are pure metal by the factory gate, so the s==2
                // superconductor count is always zero and tS never fires there
                MaxwellPostprocessorType tS = s==0 ? MaxwellPostprocessorType::SuperConductor : MaxwellPostprocessorType::ThinShellSuperConductor ;
                const Map< id_t, DomainType > & tMap = s==0 ? mTopology->block_map() :
                                                       s==1 ? tThinShellMap : tCoatingMap ;
                if ( tIDs.length() > 0 )
                {
                    uint tNumNormalConductors = 0;
                    uint tNumSuperConductors = 0;

                    for ( id_t tID : tIDs )
                    {

                        if ( !mMagneticField->block_exists( tID ) )
                            continue;

                        // edge_h carries no current in a buffer layer.
                        if ( s == 1 && tMap( tID ) == DomainType::Buffer ) continue ;

                        if ( mMagneticKernel->material(
                            mMaterialBlockAssignment( tID ) )->have(MaterialProperty::jc) )
                        {
                            ++tNumSuperConductors;
                        }
                        else
                        {
                            ++tNumNormalConductors;
                        }
                    }

                    if ( comm_size() > 1 )
                    {
                        if ( mCommRank == 0 )
                        {
                            Vector< uint > tAllNumConductors;
                            Vector< uint > tAllNumSuperConductors;
                            collect( tAllNumConductors,
                                     tNumNormalConductors );
                            collect( tAllNumSuperConductors,
                                     tNumSuperConductors );

                            tNumNormalConductors = max( tAllNumConductors );
                            tNumSuperConductors = max( tAllNumSuperConductors );
                            tAllNumConductors.fill( tNumNormalConductors );
                            tAllNumSuperConductors.fill( tNumSuperConductors );

                            comm_barrier();
                            distribute( tAllNumConductors );
                            distribute( tAllNumSuperConductors );
                        }
                        else
                        {
                            send( tNumNormalConductors );
                            send( tNumSuperConductors );
                            comm_barrier();
                            receive( tNumNormalConductors );
                            receive( tNumSuperConductors );
                        }
                    }
                    if ( tNumNormalConductors > 0 )
                    {
                        mMagneticField->postprocessors().push(
                            new MaxwellPostprocessor(
                                mMagneticKernel.get(),
                                tMap,
                                mMaterialBlockAssignment,
                                tC ) );
                    }
                    if ( tNumSuperConductors > 0 )
                    {
                        mMagneticField->postprocessors().push(
                            new MaxwellPostprocessor(
                                mMagneticKernel.get(),
                                tMap,
                                mMaterialBlockAssignment,
                                tS ) );
                    }
                }
            }

            comm_barrier();
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::init_fields()
        {
            Mesh * tMesh = mMagneticKernel->mesh() ;

            Vector< real > &tPhi = tMesh->field_exists( "phi" )
                ? tMesh->field_data( "phi" )
                : tMesh->create_field( "phi" );

            tMesh->unflag_all_nodes();

            const Vector< id_t > & tAirBlocks = mTopology->groups( DomainType::Air );
            const Vector< id_t > & tBufferBlocks = mTopology->groups( DomainType::Buffer );
            const Vector< id_t > & tFerroBlocks = mTopology->groups( DomainType::Ferro );

            for ( id_t tID : tAirBlocks )
            {
                if ( tMesh->block_exists( tID ) )
                {
                    tMesh->block( tID )->flag_nodes();
                }
            }

            // Buffer blocks carry scalar-phi DOFs and need 0.0 init,
            // otherwise their nodes start at BELFEM_QUIET_NAN.
            for ( id_t tID : tBufferBlocks )
            {
                if ( tMesh->block_exists( tID ) )
                {
                    tMesh->block( tID )->flag_nodes();
                }
            }

            if ( mFormulation == maxwell::Formulation::HPhi )
            {
                for ( id_t tID : tFerroBlocks )
                {
                    if ( tMesh->block_exists( tID ) )
                    {
                        tMesh->block( tID )->flag_nodes();
                    }
                }
            }

            for ( mesh::Node * tNode : tMesh->nodes() )
            {
                if ( tNode->is_flagged() )
                {
                    tPhi( tNode->index() ) = 0.0 ;
                }
                else
                {
                    tPhi( tNode->index() ) = BELFEM_QUIET_NAN ;
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::configure_solver( const input::Section *aSection,
                                          DofManager *aField )
        {
            SolverParameters tParams( aSection );

            aField->set_solver( tParams );
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_block_to_material_map()
        {
            Vector< id_t > tBlockIDs;
            Cell< string > tMaterials;

            this->collect_material_labels_from_domains( tBlockIDs, tMaterials );

            index_t tCount = 0;
            mMaterialBlockAssignment.clear();

            for ( id_t tID : tBlockIDs )
            {
                mMaterialBlockAssignment[ tID ] = tMaterials( tCount );
                ++tCount;
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::set_physical_tags_for_elements()
        {
            Cell< string > tMaterials;
            for ( auto tPair : mMaterialBlockAssignment )
            {
                tMaterials.push(  tPair.second );
            }
            unique( tMaterials );

            id_t tCount = 1 ;

            for ( const string & tMaterial : tMaterials )
            {
                mMaterialIDs[ tMaterial ] = tCount++ ;
            }

            for ( auto tPair : mMaterialBlockAssignment )
            {
                Cell< mesh::Element * > & tElements = mMesh->block( tPair.first )->elements() ;

                for ( mesh::Element * tElement : tElements )
                {
                    tElement->set_physical_tag( mMaterialIDs( tPair.second) );
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::collect_material_labels_from_domains(
            Vector< id_t > &aBlockIDs,
            Cell< string > &aMaterialLabels )
        {
            index_t tCount = 0;
            for ( Domain *tDomain : mDomains )
            {
                if ( tDomain->type() == DomainType::ThinShell ) continue ;
                tCount += tDomain->group_ids().length();
            }

            aBlockIDs.set_size( tCount );
            aMaterialLabels.set_size( tCount, "" );
            tCount = 0;
            for ( Domain *tDomain : mDomains )
            {
                switch ( tDomain->type() )
                {
                    case DomainType::Air:
                    {
                        for ( uint k = 0; k < tDomain->group_ids().length(); ++k )
                        {
                            aBlockIDs( tCount ) = tDomain->group_ids()( k );
                            aMaterialLabels( tCount++ ) = "air";
                        }
                        break ;
                    }
                    case DomainType::Conductor:
                    case DomainType::Ferro:
                    case DomainType::Buffer :
                    {
                        for ( uint k = 0; k < tDomain->group_ids().length(); ++k )
                        {
                            aBlockIDs( tCount ) = tDomain->group_ids()( k );
                            aMaterialLabels( tCount++ ) = tDomain->material();
                        }
                        break ;
                    }
                    case DomainType::ThinShell :
                    {
                        // pass
                        break ;
                    }
                    default:
                    {
                        for ( uint k = 0; k < tDomain->group_ids().length(); ++k )
                        {
                            aBlockIDs( tCount ) = tDomain->group_ids()( k );
                            aMaterialLabels( tCount++ ) = "inactive";
                        }
                        break ;
                    }
                }
            }

        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::synch_material_map()
        {
            if ( mCommRank == 0 )
            {
                Vector< id_t > tBlockIDs( mMaterialBlockAssignment.size() );
                Cell< string > tMaterialLabels( mMaterialBlockAssignment.size(),
                                                "" );

                index_t tCount = 0;

                for ( auto tPair : mMaterialBlockAssignment )
                {
                    tBlockIDs( tCount ) = tPair.first;
                    tMaterialLabels( tCount++ ) = tPair.second;
                }
                comm_barrier();
                broadcast( tBlockIDs );
                broadcast( tMaterialLabels );
            }
            else
            {
                comm_barrier();
                Vector< id_t > tBlockIDs;
                Cell< string > tMaterialLabels;
                broadcast( tBlockIDs );
                broadcast( tMaterialLabels );

                index_t tCount = 0;
                mMaterialBlockAssignment.clear();
                for ( id_t tID : tBlockIDs )
                {
                    mMaterialBlockAssignment[ tID ] = tMaterialLabels(
                        tCount++ );
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::create_materials()
        {
            if ( mInputFile->section_exists( "materials" ) )
            {
                MaterialFactory tFactory( mInputFile->section( "materials" ) );
                mMaterialMap = tFactory.materials() ;
            }
        }

        void
        MaxwellFactory::assign_materials()
        {
            Cell< string > tMaterialLabels ;

            Mesh * tMesh = mMagneticKernel->mesh() ;

            for ( auto tPair : mMaterialBlockAssignment )
            {
                if (tPair.second == "inactive" || ! tMesh->block_exists( tPair.first ) ) continue ;
                switch ( tMesh->block( tPair.first )->domain_type() )
                {
                    case DomainType::Conductor :
                    case DomainType::ThinShell :
                    case DomainType::Ferro :
                    case DomainType::Buffer :
                    {
                        // Buffer blocks use the phi formulation in the
                        // magnetic kernel and never query mat->rho, but the
                        // material (Magnesia by default) still needs to be
                        // registered so the thermal kernel can look it up
                        // by label later.
                        tMaterialLabels.push( tPair.second );
                        break;
                    }
                    case DomainType::LeftCoating :
                    case DomainType::RightCoating :
                    {
                        // edge-coating wall: the kernel evaluates the generic
                        // rho( T, B, beta ) law, so the material must be a
                        // pure metal. Gate on the TYPE - YBCO subclasses
                        // Metal but is MaterialType::HTS
                        //Material * tMat = mMaterialMap( tPair.second );

                        //BELFEM_ERROR( tMat->type() == MaterialType::PureMetal,
                        //    "edge coating material %s on block %lu must be a pure metal",
                        //    tPair.second.c_str(),
                        //    ( long unsigned int ) tPair.first );

                        if (    string_to_lower( tPair.second ) != "copper"
                             && string_to_lower( tPair.second ) != "cu" )
                        {
                            message( InfoLevel::Default,
                                "    Warning: edge coating material %s is not copper, but surround plating is usually Cu",
                                tPair.second.c_str() );
                        }

                        tMaterialLabels.push( tPair.second );
                        break;
                    }
                    default:
                        break;
                }
            }
            unique( tMaterialLabels );

            for ( const string &tLabel : tMaterialLabels )
            {
                Material * tMat = mMaterialMap( tLabel ) ;
                tMat->flag( 7 );
                // tagging the material so that the
                // destructor doesn't delete it
                mMagneticKernel->add_material( tLabel, tMat );
            }

            for ( uint d = 0; d < mMagneticKernel->number_of_dof_managers(); ++
                  d )
            {
                Cell< Block * > &tBlocks = mMagneticKernel->dofmgr( d )->
                    blocks();

                for ( Block *tBlock : tBlocks )
                {
                    const string &tMaterialLabel = mMaterialBlockAssignment(
                        tBlock->id() );
                    if ( tMaterialLabel != "air" && tMaterialLabel !=
                        "inactive" && tMesh->block_exists( tBlock->id() ) )
                    {
                        tBlock->set_material(
                            mMaterialBlockAssignment( tBlock->id() ) );
                    }
                }
            }

            // A thin shell next to an h-conductor recovers its normal field
            // from the conductor's Nedelec trace ( compute_h_trace ), which needs a
            // linear conductor with mu = mu0 ( mu_is_mu0 ). Rank 0, setup only.
            if ( mCommRank == 0 )
            {
                Set< id_t > tChecked ;

                for ( mesh::ThinShell * tShell : tMesh->thin_shells() )
                {
                    tChecked.clear() ;

                    for ( mesh::Facet * tFacet : tShell->facets() )
                    {
                        mesh::Element * tSides[ 2 ] = { tFacet->master(), tFacet->slave() };

                        for ( mesh::Element * tVolume : tSides )
                        {
                            if ( tVolume == nullptr ) continue ;

                            const id_t tBlockID = tVolume->block_id() ;

                            if ( tMesh->block( tBlockID )->domain_type() != DomainType::Conductor ) continue ;

                            if ( tChecked.key_exists( tBlockID ) ) continue ;

                            tChecked.insert( tBlockID );

                            const string & tLabel = mMaterialBlockAssignment( tBlockID ) ;

                            const Material * tMat = mMaterialMap.key_exists( tLabel ) ?
                                mMaterialMap( tLabel ) : nullptr ;

                            BELFEM_ERROR( mesh::interpolation_order( tVolume->type() ) == InterpolationOrder::LINEAR,
                                "conductor block %lu ( %s ) is a volume neighbor of thin shell %s but is not linear ( %s ): the shell's normal-field recovery reads one edge dof per edge of the conductor element",
                                ( long unsigned int ) tBlockID,
                                tLabel.c_str(),
                                tShell->label().c_str(),
                                to_string( tVolume->type() ).c_str() );

                            const bool tHasConstantMu = tMat != nullptr && tMat->is_constant( MaterialProperty::mu ) ;

                            const bool tIsNonmagnetic = tHasConstantMu
                                && MaxwellFactory::mu_is_mu0( tMat->constant_property( MaterialProperty::mu ) ) ;

                            BELFEM_ERROR( tIsNonmagnetic,
                                "conductor block %lu ( %s ) is a volume neighbor of thin shell %s but is not nonmagnetic ( %s ): the shell's normal-field recovery needs mu = mu0 on an h-conductor side",
                                ( long unsigned int ) tBlockID,
                                tLabel.c_str(),
                                tShell->label().c_str(),
                                tMat == nullptr ? "the block has no material" :
                                    ( tHasConstantMu ? "its constant permeability is not mu0"
                                                     : "its permeability is a B-H curve or a function, not a constant" ) );
                        }
                    }
                }
            }

            // rename mesh blocks based on material assignment.
            // iterate over all material assignments (which includes all
            // thin shell layer blocks) so that thin shells from every
            // tape get labeled, not just the ones present in the dof
            // manager block list.
            for ( auto tPair : mMaterialBlockAssignment )
            {
                const id_t tID = tPair.first ;
                const string & tMaterialLabel = tPair.second ;

                if ( tMaterialLabel == "air" || tMaterialLabel == "inactive" )
                    continue ;

                if ( ! tMesh->block_exists( tID ) )
                    continue ;

                mesh::Block * tMeshBlock = tMesh->block( tID );
                if ( tMeshBlock == nullptr )
                    continue ;

                string tDomain = string_to_lower(
                        to_string( tMeshBlock->domain_type() ) );
                tMeshBlock->label() = sprint(
                        "%s_%02u_%s",
                        tDomain.c_str(),
                        ( unsigned int ) tMeshBlock->id(),
                        tMaterialLabel.c_str() );
            }
        }

        void
        MaxwellFactory::delete_unused_materials()
        {
            for ( auto tPair : mMaterialMap )
            {
                if ( ! tPair.second->is_flagged( 7 ) )
                {
                    delete tPair.second;
                }
            }
            mMaterialMap.clear();
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::read_signed_sidesets(
                const input::Section * aSection,
                const string         & aKey,
                Protoshell           * aShell )
        {
            // A negative ID flips every facet of that sideset after master normalization
            // (see flip_thin_shell_sidesets). The layer stack is laid along the facet normal.
            // The domain-type master rule flips one outer tape when air bounds both faces,
            // so the sign specifies the intended layer direction per sideset.
            Cell< string > tWords = string_to_words( search_and_replace(
                aSection->get_string( aKey ), " ", "" ), ',' );

            Cell< id_t > tIDs ;
            Cell< id_t > tFlipped ;

            Vector< id_t > tExpanded ;

            for ( string & tWord : tWords )
            {
                if ( tWord.length() > 0 && tWord[ 0 ] == '-' )
                {
                    const string tNumber = tWord.substr( 1 );

                    // inside a range the scope of the sign is ambiguous
                    // ( -5:8 ? -5:-8 ? ), so it is refused rather than guessed
                    BELFEM_ERROR( tNumber.find( ":" ) == string::npos,
                        "thin shell %s, key %s: the sign must bind to a single id, not to the range %s — list the flipped ids individually",
                        aShell->label().c_str(),
                        aKey.c_str(),
                        tWord.c_str() );

                    BELFEM_ERROR( is_integer( tNumber ),
                        "thin shell %s, key %s: %s is not a valid signed sideset id",
                        aShell->label().c_str(),
                        aKey.c_str(),
                        tWord.c_str() );

                    const id_t tID = ( id_t ) std::stoi( tNumber );
                    tIDs.push( tID );
                    tFlipped.push( tID );
                }
                else
                {
                    // plain id or a:b range: the standard expansion applies
                    aSection->ids_from_string( tWord, tExpanded );
                    for ( index_t k = 0; k < tExpanded.length(); ++k )
                    {
                        tIDs.push( tExpanded( k ) );
                    }
                }
            }

            // hand over as vectors; sidesets() carries the absolute values,
            // so every consumer downstream stays sign-agnostic
            aShell->sidesets().set_size( tIDs.size() );
            for ( index_t k = 0; k < tIDs.size(); ++k )
            {
                aShell->sidesets()( k ) = tIDs( k );
            }

            aShell->flipped_sidesets().set_size( tFlipped.size() );
            for ( index_t k = 0; k < tFlipped.size(); ++k )
            {
                aShell->flipped_sidesets()( k ) = tFlipped( k );
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::flip_thin_shell_sidesets()
        {
            BELFEM_ASSERT( mCommRank == 0,
                "This function should only be called on rank 0" );

            for ( Protoshell * tShell : mProtoshells )
            {
                const Vector< id_t > & tFlipped = tShell->flipped_sidesets() ;

                for ( index_t k = 0; k < tFlipped.length(); ++k )
                {
                    mesh::SideSet * tSideSet = mMesh->sideset( tFlipped( k ) );

                    for ( mesh::Facet * tFacet : tSideSet->facets() )
                    {
                        // a thin-shell facet always sits between two volume
                        // elements; without a slave there is nothing to flip
                        // to and the model is broken anyway
                        BELFEM_ERROR( tFacet->has_slave(),
                            "thin shell %s: cannot flip facet %lu of sideset %lu, it has no slave element",
                            tShell->label().c_str(),
                            ( long unsigned int ) tFacet->id(),
                            ( long unsigned int ) tSideSet->id() );

                        tFacet->flip() ;
                    }

                    message( InfoLevel::Default,
                        "    thin shell %s: flipped orientation of sideset %lu ( %lu facets )",
                        tShell->label().c_str(),
                        ( long unsigned int ) tSideSet->id(),
                        ( long unsigned int ) tSideSet->number_of_facets() );
                }
            }
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::read_thin_shell_data()
        {
            const input::Section *tTopo = mInputFile->section( "topology" );

            Map< string, string > tTapeMap;

            uint tCount = 0;
            for ( uint k = 0; k < tTopo->num_sections(); ++k )
            {
                const input::Section *tSection = tTopo->section( k );
                // gate on the domain type, not the spelling: domain_type()
                // also accepts "tape" and "shell", and comparing the raw
                // string here made those sections build no shell at all
                if ( domain_type( tSection->type() ) == DomainType::ThinShell )
                {
                    tTapeMap[ tSection->label() ] = tSection->
                        key_exists( "sideset" )
                        ? tSection->get_string( "sideset" )
                        : tSection->get_string( "sidesets" );
                    ++tCount;
                }
            }

            if ( tCount == 0 )
                return;

            tCount = 0;

            Map< string, const input::Section * > tLayers;
            for ( uint k = 0; k < mInputFile->num_sections(); ++k )
            {
                const input::Section *tSection = mInputFile->section( k );

                if ( tSection->type() == "layers" )
                {
                    tLayers[ tSection->label() ] = tSection;
                }
            }

            id_t tID = 0;
            for ( uint j = 0; j < tTopo->num_sections(); ++j )
            {
                const input::Section *tSection = tTopo->section( j );
                // see the note on the counting loop above
                if ( domain_type( tSection->type() ) == DomainType::ThinShell )
                {
                    // owned here until mProtoshells takes it
                    std::unique_ptr< Protoshell > tOwner( new Protoshell( ++tID ) );
                    Protoshell *tShell = tOwner.get();
                    tShell->label() = tSection->label();

                    if ( tSection->key_exists( "sideset" ) xor tSection->
                        key_exists( "sidesets" ) )
                    {
                        if ( tSection->key_exists( "sideset" ) )
                        {
                            this->read_signed_sidesets( tSection, "sideset", tShell );
                        }
                        else if ( tSection->key_exists( "sidesets" ) )
                        {
                            this->read_signed_sidesets( tSection, "sidesets", tShell );
                        }
                        else
                        {
                            BELFEM_ERROR(
                                false,
                                "need sideset or sidesets defined for thin shell %s, not both.",
                                tSection->label().c_str() );
                        }

                        BELFEM_ERROR( tLayers.key_exists( tSection->label() ),
                                      "Layers for %s not defined.",
                                      tShell->label().c_str() );

                        const input::Section *tLayer = tLayers[ tShell->
                            label() ];

                        uint tNumLayers = tLayer->num_keys();

                        BELFEM_ERROR( tNumLayers > 0,
                            "the layers section of thin shell %s is empty",
                            tShell->label().c_str() );

                        tShell->thicknesses().set_size( tNumLayers, 0.0 );
                        tShell->materials().set_size( tNumLayers, "" );

                        const Cell< string > & tBuffer = tLayer->buffer();
                        tCount = 0 ;
                        for ( index_t k = tLayer->start(); k<tLayer->end(); ++k )
                        {
                            Cell< string > tWords = string_to_words(  tBuffer( k ) );

                            const string & tStrMat = tWords( 0 );
                            real tThickness = to_real( tWords( 2 ) );

                            value tUnit = unit_to_si( tWords( 3 ) );

                            BELFEM_ERROR( check_unit( tUnit, "m" ),
                            "Invalid thickness unit for %s, expect %s or same dimension",
                            tStrMat.c_str(), "m" );

                            tThickness *= tUnit.first ;

                            // A negative thickness inverts the layer stack and flips the
                            // sign of the QUAD4TS Jacobian. This check identifies the layer
                            // and value and rejects NaN when to_real consumes no input.
                            BELFEM_ERROR( tThickness > 0.0,
                                "Layer thickness for %s in layer stack %s must be positive, but is %s %s",
                                tStrMat.c_str(),
                                tShell->label().c_str(),
                                tWords( 2 ).c_str(),
                                tWords( 3 ).c_str() );

                            tShell->thicknesses()( tCount ) = tThickness ;
                            tShell->materials()( tCount++ ) = tStrMat ;

                        }

                        // edge coating: opt-in surround plating walls on the
                        // tape slit edges ( 3D only ); wall material and width
                        // derive from the outer stabilizer layer unless the
                        // width key overrides
                        if ( tSection->key_exists( "edge coating" ) )
                        {
                            tShell->edge_coating() =
                                tSection->get_bool( "edge coating" );

                            BELFEM_ERROR( ! tShell->edge_coating()
                                || mMesh->number_of_dimensions() == 3,
                                "edge coating on thin shell %s requires a 3D mesh",
                                tShell->label().c_str() );
                        }
                        if ( tSection->key_exists( "edge coating width" ) )
                        {
                            BELFEM_ERROR( tShell->edge_coating(),
                                "edge coating width is set on thin shell %s, but edge coating is not switched on",
                                tShell->label().c_str() );

                            tShell->edge_coating_width() =
                                tSection->get_value( "edge coating width", "m" ).first ;

                            BELFEM_ERROR( tShell->edge_coating_width() > 0.0,
                                "edge coating width on thin shell %s must be positive",
                                tShell->label().c_str() );
                        }

                        //Associate the open curves to the terminals of the thin shell
                        auto tRefuseClosed = [ & ]( const mesh::Curve * aCurve )
                        {
                            BELFEM_ERROR( ! aCurve->is_closed(),
                                "curve %lu on thin shell %s is closed, but a terminal curve must be open",
                                ( long unsigned int ) aCurve->id(),
                                tShell->label().c_str() );
                        };

                        for ( id_t tSideSetID : tShell->sidesets() )
                        {
                            for ( mesh::Curve * tCurve : mMesh->curves() )
                            {
                                if ( mMesh->number_of_dimensions() == 2)
                                {
                                    if ( tSideSetID == tCurve->sideset_a()->id() )
                                    {
                                        tRefuseClosed( tCurve ) ;
                                        tShell->terminal_curves().push(tCurve) ;
                                    }
                                }
                                else
                                {
                                    if (tCurve->sideset_a()->id() == tSideSetID )
                                    {
                                        tRefuseClosed( tCurve ) ;

                                        //Reverse SideSetA and SideSetB such that SideSetB is always the thin shell
                                        id_t tIDa =  tCurve->sideset_a()->id() ;
                                        id_t tIDb =  tCurve->sideset_b()->id() ;
                                        tCurve->sideset_a( mMesh->sideset( tIDb ) );
                                        tCurve->sideset_b( mMesh->sideset( tIDa ) );

                                        tShell->terminal_curves().push(tCurve) ;
                                    }
                                    else if (tCurve->sideset_b()->id() == tSideSetID)
                                    {
                                        tRefuseClosed( tCurve ) ;
                                        tShell->terminal_curves().push(tCurve) ;
                                    }
                                }
                            }
                        }
                        mProtoshells.push( tOwner.release() );
                    }
                    else
                    {
                        BELFEM_ERROR(
                            false, "no sidesets defined for thin shell %s.",
                            tSection->label().c_str() );
                    }
                }
            }

            for ( auto tPair : mProtoshells )
            {
                for ( id_t s : tPair->sidesets() )
                {
                    mMesh->sideset( s )->set_domain_type( DomainType::ThinShell );
                }
            }

        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::find_autopins( Cell< mesh::Node * > & aPins )
        {
            mMesh->unflag_all_nodes();
            mMesh->unflag_all_elements();
            mMesh->update_node_indices();

            Cell< graph::Vertex * > tGraph ;

            // tag all nodes that sit on air domains or buffer layers
            for ( auto tBlock : mMesh->blocks() )
            {
                if (    tBlock->domain_type() == DomainType::Buffer
                    ||  tBlock->domain_type() == DomainType::Air
                    ||  tBlock->domain_type() == DomainType::Ferro )
                {
                    {
                        Cell< mesh::Element * > & tElements = tBlock->elements() ;

                        for ( auto tElement : tElements )
                        {
                            tElement->flag();
                            for ( uint k=0; k<tElement->number_of_nodes(); ++k )
                            {
                                mesh::Node * tNode = tElement->node( k )->original() ;
                                if ( ! tNode->is_flagged() )
                                {
                                    tNode->flag() ;
                                    tGraph.push( tNode );
                                }
                            }
                        }
                    }
                }
            }

            // cancel if no points were found ( a pure h-conductor deck has
            // no phi region; the tail reads tGraph.last() )
            if ( tGraph.size() == 0 ) { return; }

            tGraph.shrink_to_fit();
            sort( tGraph, opVertexIndex );

            for ( auto tNode : tGraph )
            {
                tNode->unflag();
            }

            Graph tAdj ;

            for ( auto tVertex : tGraph )
            {
                mesh::Node * tNode = reinterpret_cast< mesh::Node * >( tVertex );

                tAdj.clear();
                tNode->flag();

                for ( uint e=0; e<tNode->number_of_elements(); ++e )
                {
                    mesh::Element * tElement = tNode->element( e );

                    if ( ! tElement->is_flagged() ) continue;

                    for ( uint k=0; k<tElement->number_of_nodes(); ++k )
                    {
                        mesh::Node * tOther = tElement->node( k )->original() ;

                        if ( ! tOther->is_flagged() )
                        {
                            tOther->flag();
                            tAdj.push( tOther );
                        }
                    }
                }

                for ( uint d=0; d<tNode->number_of_duplicates(); ++d )
                {
                    mesh::Node * tDup = tNode->duplicate( d );
                    for ( uint e=0; e<tDup->number_of_elements(); ++e )
                    {
                        mesh::Element * tElement = tDup->element( e );

                        if ( ! tElement->is_flagged() ) continue;

                        for ( uint k=0; k<tElement->number_of_nodes(); ++k )
                        {
                            mesh::Node * tOther = tElement->node( k )->original() ;

                            if ( ! tOther->is_flagged() )
                            {
                                tOther->flag();
                                tAdj.push( tOther );
                            }
                        }
                    }
                }

                if ( tNode->is_periodic() )
                {
                    mesh::Node * tPeriodic = tNode->periodic()->original();

                    for ( uint e=0; e<tPeriodic->number_of_elements(); ++e )
                    {
                        mesh::Element * tElement = tPeriodic->element( e );

                        if ( ! tElement->is_flagged() ) continue;

                        for ( uint k=0; k<tElement->number_of_nodes(); ++k )
                        {
                            mesh::Node * tOther = tElement->node( k )->original() ;

                            if ( ! tOther->is_flagged() )
                            {
                                tOther->flag();
                                tAdj.push( tOther );
                            }
                        }
                    }

                    for ( uint d=0; d<tPeriodic->number_of_duplicates(); ++d )
                    {
                        mesh::Node * tDup = tPeriodic->duplicate( d );
                        for ( uint e=0; e<tDup->number_of_elements(); ++e )
                        {
                            mesh::Element * tElement = tDup->element( e );

                            if ( ! tElement->is_flagged() ) continue;

                            for ( uint k=0; k<tElement->number_of_nodes(); ++k )
                            {
                                mesh::Node * tOther = tElement->node( k )->original() ;

                                if ( ! tOther->is_flagged() )
                                {
                                    tOther->flag();
                                    tAdj.push( tOther );
                                }
                            }
                        }
                    }
                }

                sort( tAdj, opVertexIndex );

                tVertex->init_vertex_container( tAdj.size() );

                for ( auto tOther : tAdj )
                {
                    tOther->unflag();
                    tVertex->insert_vertex( tOther );
                }
                tVertex->unflag();
            }

            // element flags were scratch for the adjacency
            mMesh->unflag_all_elements();

            sort( tGraph , opVertexID );

            // snapshot, restored after the partition search; the one-arg Cell ctor
            // only reserves
            Cell< proc_t >  tOwners( tGraph.size(), 0 );
            Cell< index_t > tLevels( tGraph.size(), 0 );
            index_t tCount = 0 ;
            for ( auto tVertex : tGraph )
            {
                tOwners( tCount )   = tVertex->owner();
                tLevels( tCount++ ) = tVertex->level();
            }

            graph::find_connected_partitions( tGraph );
            index_t tNumPins = tGraph.last()->owner() + 1 ;
            aPins.set_size( tNumPins, nullptr );

            tCount = 0 ;
            proc_t tLastOwner = gNoOwner ;
            for ( auto tVertex : tGraph )
            {
                if ( tVertex->owner() != tLastOwner )
                {
                    aPins( tCount++ ) = reinterpret_cast< mesh::Node * >( tVertex );
                    if ( tCount == tNumPins )
                    {
                        break ;
                    }
                    tLastOwner = tVertex->owner();
                }
            }

            mMesh->unflag_all_nodes();
            for ( auto tSideSet : mMesh->sidesets() )
            {
                tSideSet->flag_all_nodes();
            }

            tCount = 0 ;

            for ( mesh::Node * tStart : aPins )
            {
                graph::Vertex * tPin = graph::multibfs( tGraph, tStart->owner() );

                BELFEM_ERROR( tPin != nullptr,
                    "autopin: phi component %u vanished from the graph",
                    ( unsigned int ) tStart->owner() );

                // winner-level semantics from multibfs: 0 = the component
                // touches no sideset at all ( enclosed — any node is safe,
                // the tie-break returned its smallest id ); 1 = EVERY node
                // sits on a sideset, nothing is safely pinnable; >= 2 = an
                // interior node, the regular case
                BELFEM_ERROR( tPin->level() != 1,
                    "autopin: every node of phi component %u lies on a sideset - cannot select a safe gauge pin",
                    ( unsigned int ) tStart->owner() );

                aPins( tCount++ ) = reinterpret_cast< mesh::Node * >( tPin );
            }

            sort( tGraph , opVertexID );
            tCount = 0 ;
            for ( auto tNode : tGraph )
            {
                tNode->reset_vertex_container() ;
                tNode->set_level( tLevels( tCount  ) );
                tNode->set_owner( tOwners( tCount++ ) );
            }

            // the seed pass flagged EVERY sideset node mesh-wide, including
            // nodes outside the graph — clear both scratch planes globally
            // ( house rule: flags are cleared before AND after )
            mMesh->unflag_all_nodes( 0 );
            mMesh->unflag_all_nodes( 1 );

            mMesh->update_node_indices() ;

        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::impose_autopins()
        {
            Cell< mesh::Node * > & tPins = mMesh->autopins() ;

            // pins live on the master mesh; the dof manager syncs the fix to the workers
            if ( tPins.size() == 0 )
            {
                return ;
            }

            BELFEM_ERROR( mCommRank == 0,
                "automatic gauge pins exist only on the master mesh" );

            // element flag 0: phi blocks; node flag 1: phi fixed; node flag 0: visited.
            // All cleared before and after
            mMesh->unflag_all_elements();
            mMesh->unflag_all_nodes( 0 );
            mMesh->unflag_all_nodes( 1 );

            for ( mesh::Block * tBlock : mMesh->blocks() )
            {
                if (    tBlock->domain_type() == DomainType::Buffer
                     || tBlock->domain_type() == DomainType::Air
                     || tBlock->domain_type() == DomainType::Ferro )
                {
                    for ( mesh::Element * tElement : tBlock->elements() )
                    {
                        tElement->flag();
                    }
                }
            }

            // contacts that fix phi before the pins: symmetry planes ( master mesh ),
            // Dirichlet sidesets and gauge points
            Cell< mesh::SideSet * > tContacts ;
            Cell< mesh::Node * >    tGaugeNodes ;
            Cell< id_t >            tGaugePoints ;
            Cell< mesh::Node * >    tDirichletNodes ;
            Cell< id_t >            tDirichletSideSets ;

            for ( mesh::SideSet * tSideSet : mMesh->sidesets() )
            {
                switch ( tSideSet->domain_type() )
                {
                    case DomainType::AirSymmetry :
                    case DomainType::BufferSymmetry :
                    case DomainType::FerroSymmetry :
                    {
                        tContacts.push( tSideSet );
                        break ;
                    }
                    default :
                    {
                        break ;
                    }
                }
            }

            for ( PhysicalBoundaryCondition * tBC : mBoundaryConditionFactory->boundary_conditions() )
            {
                if ( tBC->type() == BoundaryConditionType::Dirichlet )
                {
                    // the fixed dof can belong to the original node or to its periodic master
                    for ( index_t k = 0; k < tBC->dirichlet_dofs().size(); ++k )
                    {
                        mesh::Node * tNode = static_cast< mesh::Node * >( tBC->dirichlet_dofs()( k )->mesh_basis() )->original();
                        tNode->flag( 1 );
                        tDirichletNodes.push( tNode );
                        tDirichletSideSets.push( tBC->dirichlet_sidesets()( k ) );
                    }
                }
                else if ( tBC->type() == BoundaryConditionType::Gauge )
                {
                    for ( id_t tID : tBC->domains() )
                    {
                        // create_magnetic_kernel() already refused an off-mesh point
                        mesh::Node * tNode = mMagneticKernel->dofmgr()->bearing( tID )->node();

                        BELFEM_ASSERT( tNode != nullptr,
                            "gauge point %lu has no node although its bearing was imposed",
                            ( long unsigned int ) tID );

                        tNode->original()->flag( 1 );
                        tGaugeNodes.push( tNode->original() );
                        tGaugePoints.push( tID );
                    }
                }
            }

            for ( mesh::SideSet * tSideSet : tContacts )
            {
                for ( mesh::Node * tNode : tSideSet->nodes() )
                {
                    if ( ! tNode->is_duplicate() )
                    {
                        tNode->flag( 1 );
                    }
                }
            }

            // the queue of one search, reused across the pins
            Cell< mesh::Node * > tVisited ;

            for ( mesh::Node * tNode : tPins )
            {
                mesh::Node * tContact = this->find_fixed_phi_contact( tNode, tVisited );

                for ( mesh::Node * tOther : tVisited )
                {
                    tOther->unflag( 0 );
                }

                if ( tContact != nullptr )
                {
                    id_t tSideSetID = gNoID ;
                    for ( mesh::SideSet * tSideSet : tContacts )
                    {
                        for ( mesh::Node * tOther : tSideSet->nodes() )
                        {
                            if ( tOther == tContact )
                            {
                                tSideSetID = tSideSet->id();
                                break ;
                            }
                        }
                        if ( tSideSetID != gNoID )
                        {
                            break ;
                        }
                    }
                    for ( index_t k = 0; k < tDirichletNodes.size() && tSideSetID == gNoID; ++k )
                    {
                        if ( tDirichletNodes( k ) == tContact ) tSideSetID = tDirichletSideSets( k );
                    }

                    if ( tSideSetID != gNoID )
                    {
                        message( InfoLevel::Default,
                            "    no automatic gauge pin for the phi component of node %lu: phi is already fixed at node %lu ( sideset %lu )",
                            ( long unsigned int ) tNode->id(),
                            ( long unsigned int ) tContact->id(),
                            ( long unsigned int ) tSideSetID );
                    }
                    else
                    {
                        id_t tPointID = gNoID ;
                        for ( index_t k = 0; k < tGaugeNodes.size(); ++k )
                        {
                            if ( tGaugeNodes( k ) == tContact )
                            {
                                tPointID = tGaugePoints( k );
                                break ;
                            }
                        }

                        BELFEM_ERROR( tPointID != gNoID,
                            "autopin: contact node %lu is flagged but belongs to no contact sideset and no gauge point",
                            ( long unsigned int ) tContact->id() );

                        message( InfoLevel::Default,
                            "    no automatic gauge pin for the phi component of node %lu: phi is already fixed at node %lu ( gauge point %lu )",
                            ( long unsigned int ) tNode->id(),
                            ( long unsigned int ) tContact->id(),
                            ( long unsigned int ) tPointID );
                    }
                    continue ;
                }

                message( InfoLevel::Default,
                    "    automatic gauge pin: node %lu",
                    ( long unsigned int ) tNode->id() );

                Dof * tDof = reinterpret_cast< Dof * >( tNode->dof( 0 ) ) ;

                if ( tDof->is_hanging() )
                {
                    bool tFoundNodeSource = false ;
                    for ( uint k=0; k<tDof->number_of_sources() ; ++k )
                    {
                        Dof * tOther = tDof->source( k ) ;
                        if ( tOther->entity_type() == EntityType::NODE )
                        {
                            if ( ! tOther->is_fixed() )
                            {
                                tOther->fix( 0.0 ) ;
                            }
                            tFoundNodeSource = true ;
                            break ;
                        }
                    }
                    BELFEM_ERROR( tFoundNodeSource, "Node %lu seems to be hanging, but no source seems to be a node." ,
                        ( long unsigned int ) tNode->id() );
                }
                else if ( ! tDof->is_fixed() )
                {
                    // an already-fixed dof keeps its value
                    tDof->fix( 0.0 ) ;
                }
            }

            mMesh->unflag_all_elements();
            mMesh->unflag_all_nodes( 0 );
            mMesh->unflag_all_nodes( 1 );
        }

//------------------------------------------------------------------------------

        mesh::Node *
        MaxwellFactory::find_fixed_phi_contact(
                mesh::Node           * aPin,
                Cell< mesh::Node * > & aVisited )
        {
            aVisited.clear();

            mesh::Node * tStart = aPin->original() ;
            tStart->flag( 0 );
            aVisited.push( tStart );

            // breadth first with the adjacency of find_autopins; the queue is the visited list
            index_t k = 0 ;
            while ( k < aVisited.size() )
            {
                mesh::Node * tNode = aVisited( k++ );

                if ( tNode->is_flagged( 1 ) )
                {
                    return tNode ;
                }

                this->push_phi_neighbors( tNode, aVisited );

                for ( uint d=0; d<tNode->number_of_duplicates(); ++d )
                {
                    this->push_phi_neighbors( tNode->duplicate( d ), aVisited );
                }

                if ( tNode->is_periodic() )
                {
                    mesh::Node * tPeriodic = tNode->periodic()->original();

                    this->push_phi_neighbors( tPeriodic, aVisited );

                    for ( uint d=0; d<tPeriodic->number_of_duplicates(); ++d )
                    {
                        this->push_phi_neighbors( tPeriodic->duplicate( d ), aVisited );
                    }
                }
            }

            return nullptr ;
        }

//------------------------------------------------------------------------------

        void
        MaxwellFactory::push_phi_neighbors(
                mesh::Node           * aNode,
                Cell< mesh::Node * > & aVisited )
        {
            for ( uint e=0; e<aNode->number_of_elements(); ++e )
            {
                mesh::Element * tElement = aNode->element( e );

                if ( ! tElement->is_flagged() ) continue;

                for ( uint k=0; k<tElement->number_of_nodes(); ++k )
                {
                    mesh::Node * tOther = tElement->node( k )->original() ;

                    if ( ! tOther->is_flagged( 0 ) )
                    {
                        tOther->flag( 0 );
                        aVisited.push( tOther );
                    }
                }
            }
        }

    }
}
