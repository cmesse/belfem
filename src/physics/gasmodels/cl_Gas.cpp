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

#include <utility>

#include "constants.hpp"
#include "assert.hpp"
#include "fn_sum.hpp"
#include "fn_dot.hpp"
#include "fn_gesv.hpp"
#include "fn_norm.hpp"
#include "fn_trans.hpp"
#include "fn_min.hpp"
#include "fn_max.hpp"

#include "cl_Gas.hpp"
#include "GT_globals.hpp"
#include "cl_GT_RefGas.hpp"
#include "cl_GT_RefGasFactory.hpp"

#include "cl_GM_Statevals.hpp"
#include "cl_GM_EoS.hpp"
#include "cl_GM_EoS_Idgas.hpp"
#include "cl_GM_EoS_Cubic.hpp"
#include "cl_GM_EoS_Hydrogen.hpp"
#include "cl_GM_EoS_Oxygen.hpp"
#include "cl_GM_EoS_Methane.hpp"
#include "cl_GM_EoS_Nitrogen.hpp"
#include "cl_GM_HelmholtzTransport.hpp"
#include "cl_GM_HelmholtzTransport_Methane.hpp"
#include "cl_GM_HelmholtzTransport_LemmonJacobsen.hpp"
#include "cl_GM_HelmholtzTransport_Hydrogen.hpp"
#include "cl_Timer.hpp"
#include "intpoints.hpp"

namespace belfem
{
//------------------------------------------------------------------------------

    Gas::Gas() :
            mHeatSpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax ),
            mViscositySpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax ),
            mConductivitySpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax )
    {
        // air; N, NO, O appended at zero so the other indices stay fixed
        this->initialize( {
                                  "Ar", "CH4", "CO", "CO2", "H2", "He", "Kr",
                                  "N2", "N2O", "Ne", "NO2", "O2", "O3", "Xe",
                                  "N", "NO", "O" },
                          {
                            9.34e-3,   // Ar
                            2.0e-6,    // CH4
                            2.5e-7,    // CO
                            3.14e-4,   // CO2
                            5.0e-7,    // H2
                            5.24e-6,   // He
                            1.14e-6,   // Kr
                            7.8084e-1, // N2
                            3.1e-7,    // N2O
                            1.818e-5,  // Ne
                            2.0e-8,    // NO2
                            2.0948e-1, // O2
                            8.0e-6,    // O3
                            8.7e-8,    // Xe
                            0.0,       // N
                            0.0,       // NO
                            0.0        // O
                          },
                          GasModel::IDGAS );

        /*this->initialize( {"Ar", "N2", "O2"},
        { 0.00934, 0.78084, 0.20942 },
                          GasModel::IDGAS ); */

        // { 0.78084, 0.209476, 0.009365, 0.000319 } );

    }

//----------------------------------------------------------------------------

    Gas::Gas( const string & aLabel, const GasModel aGasModel ):
            mHeatSpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax ),
            mViscositySpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax ),
            mConductivitySpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax )
    {
        Cell< string > tSpecies( 1, aLabel );
        Vector< real > tMolarFractions( 1, 1.0 );

        if( aGasModel == GasModel::HELMHOLTZ )
        {
            if( aLabel == "H2" )
            {
                mHelmholzModel = HelmholtzModel::NormalHydrogen ;
            }
            else if ( aLabel == "O2" )
            {
                mHelmholzModel = HelmholtzModel::Oxygen ;
            }
            else if ( aLabel == "CH4" )
            {
                mHelmholzModel = HelmholtzModel::Methane ;
            }
            else if ( aLabel == "N2" )
            {
                mHelmholzModel = HelmholtzModel::Nitrogen ;
            }
        }

        this->initialize( tSpecies, tMolarFractions, aGasModel );
    }

//------------------------------------------------------------------------------

    Gas::Gas( const HelmholtzModel aHelmholtzModel ) :
            mHeatSpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax ),
            mViscositySpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax ),
            mConductivitySpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax ),
            mHelmholzModel( aHelmholtzModel )
    {
        string tLabel = "" ;
        switch( aHelmholtzModel )
        {
            case( HelmholtzModel::OrthoHydrogen ):
            case( HelmholtzModel::NormalHydrogen ):
            case( HelmholtzModel::ParaHydrogen ) :
            {
                tLabel = "H2" ;
                break ;
            }
            case( HelmholtzModel::Oxygen ) :
            {
                tLabel = "O2" ;
                break ;
            }
            case( HelmholtzModel::Methane ) :
            {
                tLabel = "CH4" ;
                break ;
            }
            case( HelmholtzModel::Nitrogen ) :
            {
                tLabel = "N2" ;
                break ;
            }
            default:
            {
                BELFEM_ERROR( false, "Invalid Helmholz model");
                break ;
            }
        }

        Cell< string > tSpecies( 1, tLabel );
        Vector< real > tMolarFractions( 1, 1.0 );
        this->initialize( tSpecies, tMolarFractions, GasModel::HELMHOLTZ );
    }

//------------------------------------------------------------------------------

    Gas::Gas(
            const Cell<string> & aSpecies,
            const Vector<real> & aMolarFractions,
            const GasModel aGasModel ) :
            mHeatSpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax ),
            mViscositySpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax ),
            mConductivitySpline( gastables::gNumberOfSplinePoints, 0.0, gastables::gTmax )
    {
        // this catches a bug or wrong usage of one-entry vector
        if( aSpecies.size() == 1 )
        {
            Vector< real > tMolarFractions( 1, 1.0 );
            this->initialize( aSpecies, tMolarFractions, aGasModel );
        }
        else
        {
            this->initialize( aSpecies, aMolarFractions, aGasModel );
        }
    }

//------------------------------------------------------------------------------

    Gas::~Gas()
    {
        for ( gastables::RefGas * tRefGas : mComponents )
        {
            delete tRefGas;
        }

        for ( gastables::RefGas * tRefGas : mExtra )
        {
            delete tRefGas;
        }

        for ( gastables::RefGas * tRefGas : mViscosityInteractionRefgas )
        {
            delete tRefGas;
        }

        if( mTransport != nullptr )
        {
            delete mTransport ;
        }

        delete mEoS;
    }

//------------------------------------------------------------------------------

    void
    Gas::initialize(
            const Cell<string> & aSpecies,
            const Vector<real> & aMolarFractions,
            const GasModel aGasModel )
    {
            mGasModel = aGasModel ;

            mNumberOfComponents = aSpecies.size();

            gastables::RefGasFactory tFactory;

            BELFEM_ASSERT( mNumberOfComponents == aMolarFractions.length(),
                          "Length of Gas names and molar fractions does not match ( %u and %u )",
                          ( unsigned int ) mNumberOfComponents,
                          ( unsigned int ) aMolarFractions.length() );

            mWorkMatrix.set_size( mNumberOfComponents, mNumberOfComponents, 0.0 );
            mWorkVector.set_size( mNumberOfComponents, 0.0 );
            mWorkVector2.set_size( mNumberOfComponents, 0.0 );
            mTransportSpecies.reserve( mNumberOfComponents );

            // create the reference gases
            this->create_reference_gases( tFactory, aSpecies );

            for ( uint k = 0; k < mNumberOfComponents; ++k )
            {
                if ( mComponents( k )->is_condensed() )
                {
                    mCondensed.push( k );
                }
            }

            BELFEM_ERROR( mCondensed.size() == 0 || aGasModel == GasModel::IDGAS,
                    "a mixture with a condensed species needs the ideal gas model" );

            if ( mCondensed.size() > 0 )
            {
                mGasFractions.set_size( mNumberOfComponents, 0.0 );
            }

            this->create_viscosity_table( tFactory );

            mMassFractions.set_size( mNumberOfComponents );

            this->create_mass_properties( aMolarFractions );

            tFactory.create_helpmatrix( mHelpMatrix );

            // reserve memory for heat spline. remix_heat() fills it through
            // matrix_data(), so the mode has to be declared here: the extra row
            // is mixed from the components, which all carry entropy tables.
            mHeatSpline.matrix_data().set_size( 5, gastables::gNumberOfSplinePoints );
            mHeatSpline.set_extra_mode( spline::ExtraMode::Entropy );

            mWorkMu.set_size( gastables::gNumberOfSplinePoints );
            mWorkLambda.set_size( gastables::gNumberOfSplinePoints );

            // scratch for the duct solvers
            mFlowJacobian.set_size( 3, 3, BELFEM_QUIET_NAN );
            mFlowResidual.set_size( 3, BELFEM_QUIET_NAN );
            mFlowPivot.set_size( 3, 0 );

            // scratch for total() and the normal shock
            mTotalX.set_size( 2, BELFEM_QUIET_NAN );
            mTotalF.set_size( 2, BELFEM_QUIET_NAN );
            mTotalJacobian.set_size( 2, 2, BELFEM_QUIET_NAN );
            mTotalPivot.set_size( 2, 0 );
            mShockX.set_size( 3, BELFEM_QUIET_NAN );
            mShockY.set_size( 3, BELFEM_QUIET_NAN );
            mShockJacobian.set_size( 3, 3, BELFEM_QUIET_NAN );
            mShockPivot.set_size( 3, 0 );

            this->create_eos( aGasModel );

            this->check_thermo_exists();

            this->remix( aMolarFractions, true, true );

            mMolarFractions0 = aMolarFractions ;
    }

//------------------------------------------------------------------------------

    void
    Gas::create_reference_gases(
            gastables::RefGasFactory & aFactory,
            const Cell<string> & aLables )
    {

        Map<string, uint> tRefgasMap;

        // create the reference gases
        mComponents.set_size( mNumberOfComponents, nullptr );

        for ( uint k = 0; k < mNumberOfComponents; ++k )
        {
            const string & tLabel = aLables( k );

            // test if entry exists already ( some gases may exist twice, eg reacting and intert H2 )
            if ( !tRefgasMap.key_exists( tLabel ))
            {
                tRefgasMap[ tLabel ] = k;
            }

            mComponents( k ) = aFactory.create_refgas( tLabel );
        }

        Cell<string> tFormation;

        for ( gastables::RefGas * tRefGas : mComponents )
        {
            const Cell<string> & tElements = tRefGas->data()->elements();
            for ( uint k = 0; k < tElements.size(); ++k )
            {
                tFormation.push( tElements( k ));
            }
        }

        unique( tFormation );

        mElements.set_size( tFormation.size(), nullptr );
        mElementNames.set_size( tFormation.size(), "" );

        uint tExtraCount = 0;
        for ( string tLabel : tFormation )
        {
            if ( !tRefgasMap.key_exists( reference_element( element_to_molecule( tLabel ))))
            {
                tExtraCount++;
            }
        }

        mExtra.set_size( tExtraCount, nullptr );
        tExtraCount = 0;
        uint tCount = 0;

        for ( string tLabel : tFormation )
        {
            string tReferenceName = reference_element( element_to_molecule( tLabel ));

            mElementNames( tCount ) = tLabel;

            if ( tRefgasMap.key_exists( tReferenceName ))
            {
                mElements( tCount++ ) = mComponents( tRefgasMap( tReferenceName ));
            }
            else
            {
                gastables::RefGas * tRefGas = aFactory.create_refgas( tReferenceName );

                mElements( tCount++ ) = tRefGas;

                mExtra( tExtraCount++ ) = tRefGas;
            }

        }

        this->create_formation_table();

    }

//------------------------------------------------------------------------------

    string
    Gas::element_to_molecule( const string & aElement ) const
    {
        // special case for electron
        if ( aElement == "E" )
        {
            return string( "e-" );
        }
        // there are only 7 two atomic gases. Otherwise multiplicity is 1
        else if ( aElement == "Br" )
        {
            return string( "Br2" );
        }
        else if ( aElement == "Cl" )
        {
            return string( "Cl2" );
        }
        else if ( aElement == "F" )
        {
            return string( "F2" );
        }
        else if ( aElement == "I" )
        {
            return string( "I2" );
        }
        else if ( aElement == "O" )
        {
            return string( "O2" );
        }
        else if ( aElement == "N" )
        {
            return string( "N2" );
        }
        else if ( aElement == "H" )
        {
            return string( "H2" );
        }
        else
        {
            return aElement;
        }
    }

//------------------------------------------------------------------------------

    string
    Gas::reference_element( const string & aElement ) const
    {
        if ( aElement == "Ag" )
        {
            return string( "Ag(cr)" );
        }
        else if ( aElement == "Al" )
        {
            return string( "Al(cr)" );
        }
        else if ( aElement == "B" )
        {
            return string( "B(b)" );
        }
        else if ( aElement == "Ba" )
        {
            return string( "Ba(cr)" );
        }
        else if ( aElement == "Be" )
        {
            return string( "Be(cr)" );
        }
        else if ( aElement == "Br2" )
        {
            /* liquid, not crystal: bromine is liquid at the 298.15 K standard
             * state, and CEA anchors the assigned enthalpies of Br species to
             * Br2(L). The Br2(cr) record also ends below 298.15 K, so the
             * crystal would anchor the formation table on an extrapolation. */
            return string( "Br2(L)" );
        }
        else if ( aElement == "C" )
        {
            return string( "C(gr)" );
        }
        else if ( aElement == "Cd" )
        {
            return string( "Cd(cr)" );
        }
        else if ( aElement == "Co" )
        {
            return string( "Co(cr)" );
        }
        else if ( aElement == "Cr" )
        {
            return string( "Cr(cr)" );
        }
        else if ( aElement == "Cs" )
        {
            return string( "Cs(cr)" );
        }
        else if ( aElement == "Cu" )
        {
            return string( "Cu(cr)" );
        }
        else if ( aElement == "Ga" )
        {
            return string( "Ga(cr)" );
        }
        else if ( aElement == "Ge" )
        {
            return string( "Ge(cr)" );
        }
        else if ( aElement == "Hg" )
        {
            return string( "Hg(cr)" );
        }
        else if ( aElement == "I2" )
        {
            return string( "I2(cr)" );
        }
        else if ( aElement == "In" )
        {
            return string( "In(cr)" );
        }
        else if ( aElement == "K" )
        {
            return string( "K(cr)" );
        }
        else if ( aElement == "Li" )
        {
            return string( "Li(cr)" );
        }
        else if ( aElement == "Mg" )
        {
            return string( "Mg(cr)" );
        }
        else if ( aElement == "Mo" )
        {
            return string( "Mo(cr)" );
        }
        else if ( aElement == "Na" )
        {
            return string( "Na(cr)" );
        }
        else if ( aElement == "Nb" )
        {
            return string( "Nb(cr)" );
        }
        else if ( aElement == "Ni" )
        {
            return string( "Ni(cr)" );
        }
        else if ( aElement == "P" )
        {
            return string( "P(cr)" );
        }
        else if ( aElement == "Pb" )
        {
            return string( "Pb(cr)" );
        }
        else if ( aElement == "Rb" )
        {
            return string( "Rb(cr)" );
        }
        else if ( aElement == "Si" )
        {
            return string( "Si(cr)" );
        }
        else if ( aElement == "Sn" )
        {
            return string( "Sn(cr)" );
        }
        else if ( aElement == "Ta" )
        {
            return string( "Ta(cr)" );
        }
        else if ( aElement == "V" )
        {
            return string( "V(cr)" );
        }
        else if ( aElement == "W" )
        {
            return string( "W(cr)" );
        }
        else if ( aElement == "Zn" )
        {
            return string( "Zn(cr)" );
        }
        else
        {
            return aElement;
        }
    }

//------------------------------------------------------------------------------

    void
    Gas::create_viscosity_table( gastables::RefGasFactory & aFactory )
    {
        // allocate matrix; the sentinel must be larger than any possible pair
        // index ( up to N*(N-1)/2, which can exceed N )
        mViscosityInteractionTable.set_size(
                mNumberOfComponents,
                mNumberOfComponents,
                BELFEM_UINT_MAX );

        uint tCount = 0;

        for ( uint k = 0; k < mNumberOfComponents; ++k )
        {
            const string & tA = mComponents( k )->label();

            for ( uint i = k + 1; i < mNumberOfComponents; ++i )
            {
                const string & tB = mComponents( i )->label();

                if ( aFactory.interaction_viscosity_exists( tA, tB ))
                {
                    mViscosityInteractionRefgas.push(
                            aFactory.create_interaction_viscosity( tA, tB ));

                    mViscosityInteractionTable( i, k ) = tCount;
                    mViscosityInteractionTable( k, i ) = tCount;

                    ++tCount;
                }
            }
        }
    }

//------------------------------------------------------------------------------

    void
    Gas::create_mass_properties( const Vector<real> & aMolarFractions )
    {
        mMassFractions.set_size( mNumberOfComponents );
        mMolarMasses.set_size( mNumberOfComponents );

        for ( uint k = 0; k < mNumberOfComponents; ++k )
        {
            mMolarMasses( k ) = mComponents( k )->data()->M();
        }
    }

//------------------------------------------------------------------------------

    void
    Gas::remix( const Vector<real> & aMolarFractions,
                bool aRemixHeat,
                bool aRemixTransport )
    {

        // reset work temperature value ( needed for viscosity calculation )
        mWorkTemperature = BELFEM_REAL_MAX;

        this->remix_R( aMolarFractions );

        if ( aRemixHeat )
        {
            mEoS->remix();

            // remix heat spline
            this->remix_heat();

            // update critical point
            this->remix_critical_point();
        }

        if ( aRemixTransport )
        {
            this->remix_transport();
        }
    }
//------------------------------------------------------------------------------

    void
    Gas::remix_mass( const Vector<real> & aMassFractions,
                     bool aRemixHeat,
                     bool aRemixTransport )
    {
        BELFEM_ASSERT( aMassFractions.length() == mNumberOfComponents,
                      "size of mass vector does not match ( %u vs %u )",
                      ( unsigned int ) aMassFractions.length(),
                      ( unsigned int ) mNumberOfComponents );

        // reset work temperature value ( needed for viscosity calculation )
        mWorkTemperature = BELFEM_REAL_MAX;

        // the composition changes, so every cached state value is stale
        mStatevals.reset();

        mMassFractions = aMassFractions / sum( aMassFractions );

        for( uint k=0; k<mNumberOfComponents; ++k )
        {
            mMolarFractions( k ) = mMassFractions( k ) / mMolarMasses( k );
        }

        // make molar fractions partition of unity
        mMolarFractions /= sum( mMolarFractions );

        mMassFractions = mMolarFractions % mMolarMasses;

        mStatevals.set( BELFEM_STATEVAL_M, sum( mMassFractions ) );

        mMassFractions /= mM;

        // gas moles only; condensed volume neglected
        mStatevals.set( BELFEM_STATEVAL_R, constant::Rm * this->gas_fraction() / mM );

        if ( mCondensed.size() > 0 )
        {
            mGasFractions = mMolarFractions;

            for ( index_t k : mCondensed )
            {
                mGasFractions( k ) = 0.0;
            }

            mGasFractions /= this->gas_fraction();
        }

        if( aRemixHeat )
        {
            mEoS->remix();

            // remix heat spline
            this->remix_heat();

            // update critical point
            this->remix_critical_point();
        }

        if( aRemixTransport )
        {
            this->remix_transport();
        }
    }

//------------------------------------------------------------------------------

    void
    Gas::reset_mixture()
    {
        this->remix( mMolarFractions0 );
    }

//------------------------------------------------------------------------------

    real
    Gas::R( const real T, const real p ) const
    {
        return mR;
    }

//------------------------------------------------------------------------------

    real
    Gas::M( const real T, const real p ) const
    {
        return mM;
    }

//------------------------------------------------------------------------------

    void
    Gas::remix_R( const Vector<real> & aMolarFractions )
    {
        BELFEM_ASSERT( aMolarFractions.length() == mNumberOfComponents,
                      "size of molar vector does not match ( %u vs %u )",
                      ( unsigned int ) aMolarFractions.length(),
                      ( unsigned int ) mNumberOfComponents );

        // the composition changes, so every cached state value is stale
        mStatevals.reset();

        mMolarFractions = aMolarFractions;

        // make molar fractions partition of unity
        mMolarFractions /= sum( mMolarFractions );

        mMassFractions = mMolarFractions % mMolarMasses;

        mStatevals.set( BELFEM_STATEVAL_M, sum( mMassFractions ) );

        mMassFractions /= mM;

        // gas moles only; condensed volume neglected
        mStatevals.set( BELFEM_STATEVAL_R, constant::Rm * this->gas_fraction() / mM );

        if ( mCondensed.size() > 0 )
        {
            mGasFractions = mMolarFractions;

            for ( index_t k : mCondensed )
            {
                mGasFractions( k ) = 0.0;
            }

            mGasFractions /= this->gas_fraction();
        }
    }

//------------------------------------------------------------------------------

    void
    Gas::create_eos( const GasModel & aGasModel )
    {
        switch ( aGasModel )
        {
            case ( GasModel::IDGAS ) :
            {
                mEoS = new gasmodels::EoS_Idgas( *this );
                this->link_to_idgas_property_functions();
                break;
            }
            case ( GasModel::SRK ) :
            case ( GasModel::PR ) :
            {
                mEoS = new gasmodels::EoS_Cubic( *this, aGasModel );
                this->link_to_realgas_property_functions();
                break;
            }
            case( GasModel::HELMHOLTZ ) :
            {
                BELFEM_ERROR( mNumberOfComponents == 1,
                             "a Gas can only have one component if the Helmholtz EoS is used" );

                // we need to write these values manually, because remix has not been called yet
                mStatevals.set( BELFEM_STATEVAL_M, mComponents( 0 )->M() ) ;
                mStatevals.set( BELFEM_STATEVAL_R, constant::Rm / mComponents( 0 )->M() ) ;

                mMassFractions.set_size( 1, 1.0 );
                mMolarFractions.set_size( 1, 1.0 );
                mMolarFractions0.set_size( 1, 1.0 );

                switch( mHelmholzModel )
                {
                    case( HelmholtzModel::NormalHydrogen ) :
                    case( HelmholtzModel::ParaHydrogen   ) :
                    case( HelmholtzModel::OrthoHydrogen  ) :
                    {
                        mEoS = new gasmodels::EoS_Hydrogen( *this, mHelmholzModel );

                        /* Muzny viscosity and Assael thermal conductivity.
                         * the viscosity correlation is for normal hydrogen and
                         * serves all three spin isomers, the conductivity
                         * tables are isomer aware, see the class header */
                        mTransport = new gasmodels::HelmholtzTransport_Hydrogen(
                                *this, mHelmholzModel );

                        break ;
                    }
                    case( HelmholtzModel::Oxygen ) :
                    {
                        mEoS = new gasmodels::EoS_Oxygen( *this );

                        mTransport = new gasmodels::HelmholtzTransport_LemmonJacobsen(
                                *this, HelmholtzModel::Oxygen );

                        break ;
                    }
                    case( HelmholtzModel::Methane ) :
                    {
                        mEoS = new gasmodels::EoS_Methane( *this );
                        mTransport = new gasmodels::HelmholtzTransport_Methane( *this );

                        break ;
                    }
                    case( HelmholtzModel::Nitrogen ) :
                    {
                        mEoS = new gasmodels::EoS_Nitrogen( *this );

                        mTransport = new gasmodels::HelmholtzTransport_LemmonJacobsen(
                                *this, HelmholtzModel::Nitrogen );

                        break ;
                    }
                    default:
                    {
                        BELFEM_ERROR( false, "unknown helmholtz model" );
                        break;
                    }
                }
                this->link_to_helmholtz_property_functions() ;
                break ;
            }
            default :
            {
                BELFEM_ERROR( false, "unknown gas model" );
                break;
            }
        }
    }

//------------------------------------------------------------------------------

    void
    Gas::remix_heat()
    {
        Matrix<real> & tData = mHeatSpline.matrix_data();

        tData.fill( 0.0 );

        for ( size_t k = 0; k < mNumberOfComponents; ++k )
        {
            Matrix<real> & tRefGasData = mComponents( k )->heat_spline()->matrix_data();

            for ( size_t j = 0; j < gastables::gNumberOfSplinePoints; ++j )
            {
                for ( size_t i = 0; i < 5; ++i )
                {
                    tData( i, j ) += mMolarFractions( k ) * tRefGasData( i, j );
                }
            }
        }

        // scale unit to J/kg
        tData /= mM;

        // additional term for idgas_s
        this->update_mixture_entropy() ;
    }
//------------------------------------------------------------------------------

    void
    Gas::remix_critical_point()
    {
        mEoS->eval_critical_point( mTcrit, mPcrit, mVcrit );

        // stiel thodos parameter
        mGamma = std::pow( mTcrit, 1.0 / 6.0 )
                 * std::pow( mM * 1000, 0.5 )               // scale: kg->g
                 * std::pow( mPcrit / 1.01325e5, -2.0 / 3.0 ) // scale: Pa->atm
                 * std::pow( mPcrit * mVcrit / ( mR * mTcrit ), 5 ) // Z_crit
                 / 4184; // scale:J -> cal

        // lucas parameter ( VDI Da 22 - 91 )
        mXi = 0.176 * std::pow( mTcrit, 1.0 / 6.0 )
              * std::pow( mM * 1000, -0.5 )
              * std::pow( mPcrit / 1e5, -2.0 / 3.0 );

    }

//------------------------------------------------------------------------------

    void
    Gas::remix_transport()
    {
        // exactly zero: tiny fractions still enter the denominators
        const Vector<real> & tX = this->transport_fractions();

        mTransportSpecies.clear();
        for ( index_t k = 0; k < mNumberOfComponents; ++k )
        {
            if ( tX( k ) != 0.0 )
            {
                mTransportSpecies.push( k );
            }
        }

        real tT = 0;

        for ( uint k = 0; k < gastables::gNumberOfSplinePoints; ++k )
        {
            mWorkMu( k ) = this->cea_mu( tT );

            mWorkLambda( k ) = this->cea_lambda( tT );

            tT += gastables::gDeltaT;
        }

        mViscositySpline.update_data( mHelpMatrix, mWorkMu );
        mConductivitySpline.update_data( mHelpMatrix, mWorkLambda );
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_cp( const real T, const real p ) const
    {
        return mHeatSpline.deval( T, this->spline_col( T ) );
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_dcpdT( const real T, const real p ) const
    {
        return mHeatSpline.ddeval( T, this->spline_col( T ) );
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_cv( const real T, const real p ) const
    {
        return this->cp( T, p ) - this->R( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_gamma( const real T, const real p ) const
    {
        real tCp = this->cp( T, p );
        return tCp / ( tCp - this->R( T, p ) );
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_c( const real T, const real p ) const
    {
        return std::sqrt( this->idgas_gamma( T, p ) * this->R( T, p ) * T );
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_h( const real T, const real p ) const
    {
        return mHeatSpline.eval( T, this->spline_col( T ) );
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_s( const real T, const real p ) const
    {
        return ( std::log( gastables::gPref / p ) + mMixtureEntropy )
            * this->R( T, p )
        + mHeatSpline.entropy( T, this->spline_col( T ) ) ;
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_dsdT( const real T, const real p ) const
    {
        return mHeatSpline.dentropy( T, this->spline_col( T ) );
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_dsdp( const real T, const real p ) const
    {
        return -this->R( T, p ) / p;
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_mu( const real T, const real p ) const
    {
        return mViscositySpline.eval( T, this->spline_col( T ) );
    }

//------------------------------------------------------------------------------

    real
    Gas::idgas_lambda( const real T, const real p ) const
    {
        return mConductivitySpline.eval( T, this->spline_col( T ) );
    }

//------------------------------------------------------------------------------

    /**
     * REFERENCE PRESSURE CONVENTION OF THE REAL GAS FUNCTIONS
     *
     * The heat spline holds the CEA standard state: the IDEAL gas at
     * gPref = 1 bar. The ideal gas functions evaluate the spline directly and do
     * not use departure functions, so idgas_cp is the spline derivative. The real
     * gas functions below add the departure at ( T, p ) and subtract the departure
     * at ( T, gPref ).
     *
     * The subtraction enforces continuity between models. At 1 bar, the two
     * departure terms cancel, the result is the spline value, and SRK and PR reduce
     * exactly to the ideal gas model at the reference pressure. The departure
     * splines are rebuilt whenever the gas model changes, so the convention holds
     * for each cubic model. Helmholtz does not use this path because it takes
     * caloric properties from the equation of state.
     *
     * The subtraction also defines what the spline represents. If the spline held
     * the REAL gas value at 1 bar, this assembly would be exact:
     *
     *     h( T, p ) = h_real( T, gPref ) + hdep( T, p ) - hdep( T, gPref )
     *
     * The spline instead holds the ideal gas value at 1 bar. The result therefore
     * differs from the real gas enthalpy by the departure at 1 bar, which varies
     * with temperature. Dropping the subtraction gives the other self consistent
     * choice:
     *
     *     h( T, p ) = h_ideal( T ) + hdep( T, p )
     *
     * That expression gives the true real gas property, but it introduces a step
     * when switching from the ideal gas model to a cubic model at 1 bar. The step is
     * the real departure from ideality, not an artifact. This path cannot provide
     * both model continuity and the exact real gas property relative to the ideal
     * spline.
     */
    real
    Gas::realgas_cp( const real T, const real p ) const
    {
        return mHeatSpline.deval( T, this->spline_col( T ) )
               + mEoS->cpdep( T, p )
               - mEoS->cpdep0( T );
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_dcpdT( const real T, const real p ) const
    {
        real tCPDEP2 = mEoS->cpdep( T+1.0, p )  - mEoS->cpdep0( T+1.0 );
        real tCPDEP1 = mEoS->cpdep( T-1.0, p )  - mEoS->cpdep0( T-1.0 );

        return mHeatSpline.ddeval( T, this->spline_col( T ) ) + 0.5 * ( tCPDEP2 - tCPDEP1 );
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_cv( const real T, const real p ) const
    {
        // ( 2.11 )
        return this->cp( T, p ) - p * this->v( T, p ) * T
                                    * this->alpha( T, p ) * this->beta( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_gamma( const real T, const real p ) const
    {
        // ( 2.20 )
        return this->cp( T, p ) * this->beta( T, p ) /
               ( this->cv( T, p ) * this->alpha( T, p ));
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_c( const real T, const real p ) const
    {
        // c^2 = gamma_pv * p * v with gamma_pv from ( 2.20 ):
        // the cp factor was missing here ( result had units of Kelvin )
        return std::sqrt( p * this->v( T, p ) * this->cp( T, p )
                          * this->beta( T, p ) /
                          ( this->alpha( T, p ) * this->cv( T, p )));
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_h( const real T, const real p ) const
    {
        return mHeatSpline.eval( T, this->spline_col( T ) )
               + mEoS->hdep( T, p )
               - mEoS->hdep0( T );
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_s( const real T, const real p ) const
    {
        // Entropy includes an ideal gas pressure term; enthalpy and heat capacity do not.
        // The ideal gas change is:
        //     s2^0 - s1^0 = int cp^0/T dT - R ln( p2/p1 )
        // Therefore mR*log( gPref/p ) belongs to the IDEAL GAS contribution,
        // referenced to gPref = 1 bar. It is not a departure term and is not sdep.
        // See the reference pressure note above Gas::realgas_cp.
        // The pressure and mixture terms are identical to the ones in idgas_s,
        // so the cubic models reduce to the ideal gas at gPref.
        return ( std::log( gastables::gPref / p ) + mMixtureEntropy )
               * this->R( T, p )
               + mHeatSpline.entropy( T, this->spline_col( T ) )
               + mEoS->sdep( T, p )
               - mEoS->sdep0( T );
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_dsdT( const real T, const real p ) const
    {
        // This is the temperature derivative of realgas_s. The ideal gas pressure
        // term in entropy is constant in T, so it is absent here.
        return mHeatSpline.dentropy( T, this->spline_col( T ) )
               + mEoS->dsdepdT( T, p )
               - mEoS->dsdepdT0( T );
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_dsdp( const real T, const real p ) const
    {
        return -mR / p + mEoS->dsdepdp( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_mu( const real T, const real p ) const
    {
        real mu = mViscositySpline.eval( T, this->spline_col( T ) );

        mu += this->mu_dep( mu, T, p );

        BELFEM_ASSERT( mu > 0.0 && mu < 1.0,
                      "Error in mu" );

        return mu;
    }

//------------------------------------------------------------------------------

    real
    Gas::realgas_lambda( const real T, const real p ) const
    {

        real lambda = mConductivitySpline.eval( T, this->spline_col( T ) )
                       + this->lambda_dep( T, p );

        BELFEM_ASSERT( lambda > 0.0 && lambda < 1.0,
                      "Error in lambda" );

        return lambda;
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_cp( const real T, const real p ) const
    {
        return mEoS->cp( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_dcpdT( const real T, const real p ) const
    {
        real tT1 = T * 0.9999 ;
        real tT2 = T * 1.0001 ;

        return ( mEoS->cp( tT2, p ) - mEoS->cp( tT1, p ) ) / ( tT2 - tT1 );
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_cv( const real T, const real p ) const
    {
        return mEoS->cv( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_gamma( const real T, const real p ) const
    {
        return this->cp( T, p ) * this->beta( T, p ) /
           ( this->cv( T, p ) * this->alpha( T, p ) );
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_c( const real T, const real p ) const
    {
        return mEoS->w( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_h( const real T, const real p ) const
    {
        return mEoS->h( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_s( const real T, const real p ) const
    {
        return mEoS->s( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_dsdT( const real T, const real p ) const
    {
        return mEoS->dsdT( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_dsdp( const real T, const real p ) const
    {
        return mEoS->dsdp( T, p ) ;
    }

//------------------------------------------------------------------------------

    real
    Gas::helmholtz_mu( const real T, const real p ) const
    {
        return mTransport->mu( T, p );
    }
//------------------------------------------------------------------------------

    real
    Gas::helmholtz_lambda( const real T, const real p ) const
    {
        return mTransport->lambda( T, p );
    }

//------------------------------------------------------------------------------
    void
    Gas::evaluate_viscosity_interaction( const real T ) const
    {
        // - - - - - - - - - - - - - - - - - - - -
        // Step 1: Update Viscosity of components
        // - - - - - - - - - - - - - - - - - - - -
        for ( index_t k : mTransportSpecies )
        {
            const gastables::RefGas * tComponent = mComponents( k );

            mWorkVector( k ) = tComponent->mu( T );
        }

        mWorkMatrix.fill( 0.0 );

        uint k;

        // - - - - - - - - - - - - - - - - - - - - - - -
        // Step 2: Calculate interaction parameter Phi
        // - - - - - - - - - - - - - - - - - - - - - - -
        for ( index_t i : mTransportSpecies )
        {
            // read-only handle: this pass only evaluates the components
            const gastables::RefGas * tComponent_i = mComponents( i );

            if ( tComponent_i->has_viscosity() )
            {
                const double & tM_i = tComponent_i->data()->M();
                const double & tMu_i = mWorkVector( i );

                for ( index_t j : mTransportSpecies )
                {
                    if ( i != j )
                    {
                        const gastables::RefGas * tComponent_j = mComponents( j );

                        if ( tComponent_j->has_viscosity() )
                        {
                            const double & tM_j = tComponent_j->data()->M();
                            const double & tMu_j = mWorkVector( j );

                            k = mViscosityInteractionTable( i, j );
                            if ( k != BELFEM_UINT_MAX )
                            {
                                // NASA RP-1311 ( 5.7 )
                                mWorkMatrix( i, j ) = tMu_i /
                                                      mViscosityInteractionRefgas( k )->mu( T )
                                                      * 2.0 * tM_j / ( tM_i + tM_j );
                            }
                            else
                            {
                                // NASA RP-1311 ( 5.5 )
                                mWorkMatrix( i, j ) = 0.25 *
                                                      std::pow(
                                                              1.0 +
                                                              std::sqrt(( tMu_i / tMu_j )
                                                                        * std::sqrt( tM_j / tM_i )), 2 )
                                                      * std::sqrt( 2.0 * tM_j / ( tM_i + tM_j ));
                            }
                        }
                        else
                        {
                            mWorkMatrix( i, j ) = 0.0;
                        }
                    }
                    else
                    {
                        mWorkMatrix( i, j ) = 0.0;
                    }
                } // end j-loop
            }
            else
            {
                for ( index_t j : mTransportSpecies )
                {
                    mWorkMatrix( i, j ) = 0.0;
                }
            }
        } // end i-loop

        BELFEM_ASSERT( this->unlisted_interaction_is_zero(),
                      "a component outside the list has a viscosity interaction term" );

        mWorkTemperature = T;
    }

//------------------------------------------------------------------------------

    void
    Gas::evaluate_conductivity_interaction( const real T ) const
    {
        if ( T != mWorkTemperature )
        {
            this->evaluate_viscosity_interaction( T );
        }

        // - - - - - - - - - - - - - - - - - - - -
        // Step 1: Update Conductivities
        // - - - - - - - - - - - - - - - - - - - -
        for ( index_t k : mTransportSpecies )
        {
            const gastables::RefGas * tComponent = mComponents( k );

            mWorkVector2( k ) = tComponent->lambda( T );
        }

        for ( index_t i : mTransportSpecies )
        {
            // read-only handle: this pass only evaluates the components
            const gastables::RefGas * tComponent_i = mComponents( i );

            if ( tComponent_i->has_conductivity() && tComponent_i->has_viscosity())
            {
                const double & tM_i = tComponent_i->data()->M();

                for ( index_t j : mTransportSpecies )
                {
                    if ( i != j )
                    {
                        const gastables::RefGas * tComponent_j = mComponents( j );

                        if ( tComponent_j->has_conductivity() && tComponent_j->has_viscosity())
                        {
                            const double & tM_j = tComponent_j->data()->M();
                            // NASA RP-1311 ( 5.6 )
                            mWorkMatrix( i, j ) *= 1.0 + 2.41 * ( tM_i - tM_j )
                                                         * ( tM_i - 0.142 * tM_j ) /
                                                         std::pow( tM_i + tM_j, 2 );

                            // The Wassiljeva/Mason/Saxena form ( VDI D1, 108a ) is rejected.
                            // It is worse than the Gordon and McBride form.
                        }
                        else
                        {
                            mWorkMatrix( i, j ) = 0.0;
                        }

                    }
                    else
                    {
                        mWorkMatrix( i, j ) = 0.0;
                    }
                } // end j-loop
            }
            else
            {
                for ( index_t j : mTransportSpecies )
                {
                    mWorkMatrix( i, j ) = 0.0;
                }
            }
        }

        BELFEM_ASSERT( this->unlisted_interaction_is_zero(),
                      "a component outside the list has a conductivity interaction term" );

        mWorkTemperature = BELFEM_REAL_MAX;
    }

//------------------------------------------------------------------------------

    bool
    Gas::unlisted_interaction_is_zero() const
    {
        // the list is in ascending order
        std::size_t tNext = 0;

        for ( uint k = 0; k < mNumberOfComponents; ++k )
        {
            if ( tNext < mTransportSpecies.size() && mTransportSpecies( tNext ) == k )
            {
                ++tNext;
                continue;
            }
            for ( uint l = 0; l < mNumberOfComponents; ++l )
            {
                if ( mWorkMatrix( k, l ) != 0.0 || mWorkMatrix( l, k ) != 0.0 )
                {
                    return false;
                }
            }
        }
        return true;
    }

//------------------------------------------------------------------------------

    real
    Gas::cea_mu( const real T ) const
    {

        this->evaluate_viscosity_interaction( T );

        const Vector<real> & tX = this->transport_fractions();

        real mu = 0.0;

        mWorkVector2 = mWorkMatrix * tX;

        for ( uint i = 0; i < mNumberOfComponents; ++i )
        {
            if ( tX( i ) > BELFEM_EPSILON_X && mComponents( i )->has_viscosity() )
            {

                mu += tX( i ) * mWorkVector( i ) /
                       ( tX( i ) + mWorkVector2( i ));

            }

        }

        return mu;
    }

//------------------------------------------------------------------------------

    real
    Gas::cea_lambda( const real T ) const
    {

        this->evaluate_conductivity_interaction( T );

        const Vector<real> & tX = this->transport_fractions();

        real lambda = 0.0;

        mWorkVector = mWorkMatrix * tX;

        for ( uint i = 0; i < mNumberOfComponents; ++i )
        {
            if ( tX( i ) > BELFEM_EPSILON_X && mComponents( i )->has_conductivity())
            {
                lambda += tX( i ) * mWorkVector2( i ) /
                           ( tX( i ) + mWorkVector( i ));
            }

        }

        return lambda;
    }

//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
// Thermodynamic States
//------------------------------------------------------------------------------

    real
    Gas::p( const real T, const real v ) const
    {
        mStatevals.update_Tv( T, v );

        if ( !mStatevals.test( BELFEM_STATEVAL_P ))
        {
            mStatevals.set(
                    BELFEM_STATEVAL_P,
                    mEoS->p( T, v ));
        }

        return mStatevals.get( BELFEM_STATEVAL_P );
    }

//------------------------------------------------------------------------------

    real
    Gas::v( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_V ))
        {
            mStatevals.set( BELFEM_STATEVAL_V,
                            mEoS->v( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_V );
    }

//------------------------------------------------------------------------------

    real
    Gas::rho( const real T, const real p ) const
    {
        return 1.0 / this->v( T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::T( const real p, const real v ) const
    {
        mStatevals.update_pv( p, v );

        if ( !mStatevals.test( BELFEM_STATEVAL_T ))
        {
            mStatevals.set( BELFEM_STATEVAL_T,
                            mEoS->T( p, v ));
        }

        return mStatevals.get( BELFEM_STATEVAL_T );
    }

//------------------------------------------------------------------------------

    real
    Gas::cp( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_CP ))
        {
            mStatevals.set( BELFEM_STATEVAL_CP,
                            ( this->*mFunctionCp )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_CP );
    }

//------------------------------------------------------------------------------

    // dissociation enthalpy ( only for tablegas at this time )
    real
    Gas::hd( const real T, const real p ) const
    {
        return 0.0 ;
    }

//------------------------------------------------------------------------------

    real
    Gas::dcpdT( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_DCPDT ))
        {
            mStatevals.set( BELFEM_STATEVAL_DCPDT,
                            ( this->*mFunctiondCpdT )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_DCPDT );
    }

//------------------------------------------------------------------------------

    real
    Gas::cv( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_CV ))
        {
            mStatevals.set( BELFEM_STATEVAL_CV,
                            ( this->*mFunctionCv )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_CV );
    }

//------------------------------------------------------------------------------

    real
    Gas::gamma( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_GAMMA ))
        {
            mStatevals.set( BELFEM_STATEVAL_GAMMA,
                            ( this->*mFunctionGamma )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_GAMMA );
    }

//------------------------------------------------------------------------------

    real
    Gas::c( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_C ))
        {
            mStatevals.set( BELFEM_STATEVAL_C,
                            ( this->*mFunctionC )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_C );
    }

//------------------------------------------------------------------------------

    real
    Gas::u( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_U ))
        {
            mStatevals.set( BELFEM_STATEVAL_U,
                            ( this->*mFunctionH )( T, p )
                            - p * this->v( T, p ) );
        }

        return mStatevals.get( BELFEM_STATEVAL_U );
    }

//------------------------------------------------------------------------------

    real
    Gas::h( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_H ))
        {
            mStatevals.set( BELFEM_STATEVAL_H,
                            ( this->*mFunctionH )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_H );
    }

//------------------------------------------------------------------------------

    real
    Gas::s( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_S ))
        {
            mStatevals.set( BELFEM_STATEVAL_S,
                            ( this->*mFunctionS )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_S );
    }

//------------------------------------------------------------------------------

    real
    Gas::dsdT( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_DSDT ))
        {
            mStatevals.set( BELFEM_STATEVAL_DSDT,
                            ( this->*mFunctionDSDT )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_DSDT );
    }

//------------------------------------------------------------------------------

    real
    Gas::dsdp( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_DSDP ))
        {
            mStatevals.set( BELFEM_STATEVAL_DSDP,
                            ( this->*mFunctionDSDP )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_DSDP );
    }

//------------------------------------------------------------------------------

    real
    Gas::mu( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_MU ))
        {
            mStatevals.set( BELFEM_STATEVAL_MU,
                            ( this->*mFunctionMU )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_MU );
    }

//------------------------------------------------------------------------------

    real
    Gas::lambda( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_LAMBDA ))
        {
            mStatevals.set( BELFEM_STATEVAL_LAMBDA,
                            ( this->*mFunctionLAMBDA )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_LAMBDA );
    }

//------------------------------------------------------------------------------

    real
    Gas::Pr( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_PR ))
        {
            mStatevals.set( BELFEM_STATEVAL_PR,
                            this->cp( T, p ) * this->mu( T, p ) /
                            this->lambda( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_PR );
    }

//------------------------------------------------------------------------------

    void
    Gas::create_formation_table()
    {
        const uint tNumElements = mElements.size();
        mFormationTable.set_size( mNumberOfComponents, tNumElements, 0.0 );
        mFormationWork.set_size( tNumElements );

        for ( uint j = 0; j < tNumElements; ++j )
        {
            mFormationWork( j ) = mElements( j )->data()->component_multiplicity(
                    mElementNames( j ) );
        }

        for ( uint i = 0; i < mNumberOfComponents; ++i )
        {
            gastables::RefGas * tSpecie = mComponents( i );

            for ( uint j = 0; j < tNumElements; ++j )
            {
                mFormationTable( i, j ) = tSpecie->data()->component_multiplicity(
                        mElementNames( j )) / mFormationWork( j );
            }
        }
    }

//------------------------------------------------------------------------------

    void
    Gas::Hf( const real T, Vector<real> & aHf ) const
    {
        aHf.fill( 0.0 );

        uint tCount = 0;
        for ( gastables::RefGas * tSpecie: mComponents )
        {
            aHf( tCount++ ) +=  tSpecie->H( T ) -  tSpecie->H_ref() + tSpecie->data()->Hf();
        }

        tCount = 0;
        for ( gastables::RefGas * tElement: mElements )
        {
            mFormationWork( tCount++ ) = tElement->H( T ) - tElement->H_ref();
        }

        aHf -= mFormationTable * mFormationWork;
    }

//------------------------------------------------------------------------------

    void
    Gas::Gibbs( const real T, Vector<real> & aGibbs ) const
    {
        uint tCount = 0;
        for ( gastables::RefGas * tSpecie: mComponents )
        {
            aGibbs( tCount++ ) = -tSpecie->S( T );
        }

        tCount = 0;
        for ( gastables::RefGas * tElement: mElements )
        {
            mFormationWork( tCount++ ) = tElement->S( T );
        }

        aGibbs += mFormationTable * mFormationWork;

        aGibbs *= T;

        tCount = 0;
        for ( gastables::RefGas * tSpecie: mComponents )
        {
            aGibbs( tCount++ ) +=  tSpecie->H( T ) -  tSpecie->H_ref() + tSpecie->data()->Hf();
        }

        tCount = 0;
        for ( gastables::RefGas * tElement: mElements )
        {
            mFormationWork( tCount++ ) = tElement->H( T ) - tElement->H_ref();
        }

        aGibbs -= mFormationTable * mFormationWork;
    }

//------------------------------------------------------------------------------

    void
    Gas::dGibbsdT( const real T, Vector< real > & aGibbs ) const
    {

        uint tCount = 0;
        for ( gastables::RefGas * tSpecie: mComponents )
        {
            aGibbs( tCount++ ) = -( tSpecie->S( T ) + T * tSpecie->dSdT( T ) );
        }

        tCount = 0;
        for ( gastables::RefGas * tElement: mElements )
        {
            mFormationWork( tCount++ ) = tElement->S( T ) + T * tElement->dSdT( T );
        }

        aGibbs += mFormationTable * mFormationWork;

        tCount = 0;
        for ( gastables::RefGas * tSpecie: mComponents )
        {
            aGibbs( tCount++ ) += tSpecie->Cp( T );
        }

        tCount = 0;
        for ( gastables::RefGas * tElement: mElements )
        {
            mFormationWork( tCount++ ) = tElement->Cp( T );
        }

        aGibbs -= mFormationTable * mFormationWork;
    }

//------------------------------------------------------------------------------

    void
    Gas::compute_equilibrium( const real T, const real p, Vector< real > & aX )
    {
        this->check_equilibrium_input( T, p, aX );

        // the charge balance of an ionised list is not an element with a
        // positive amount, which compute_equilibrium_condensed() requires
        bool tIonized = false;
        for ( uint e = 0; e < mElements.size(); ++e )
        {
            tIonized = tIonized || mElementNames( e ) == "E";
        }

        if( mNumberOfComponents > 1 && ( mCondensed.size() > 0 || ! tIonized ) )
        {
            BELFEM_ERROR( ! tIonized,
                    "ionized species are not supported together with condensed species" );

            this->compute_equilibrium_condensed( T, p, aX );
        }
        else if( mNumberOfComponents > 1 )
        {
            // minuimum composition a gas may have
            real tEpsilon = 1E-9;

            uint tMaxNumIterations = 1000;

            real tOmega0 = 0.9;

            // we reset the work temperature, so that we can use the work vectors safely
            mWorkTemperature = BELFEM_REAL_MAX;

            const uint tNumElements = mElements.size();

            if ( mPivotRAND.length() != tNumElements + 1 )
            {
                mWorkVectorRAND0.set_size( tNumElements + 1 );
                mWorkVectorRAND1.set_size( tNumElements );
                mWorkVectorRAND2.set_size( tNumElements );
                mWorkMatrixRAND.set_size( tNumElements + 1,
                                          tNumElements + 1 );
                mPivotRAND.set_size( tNumElements + 1 );
            }

            mEqPresent.clear();
            mEqActive.clear();
            for ( uint k = 0; k < mNumberOfComponents; ++k )
            {
                mEqPresent.push( k );
            }
            for ( uint e = 0; e < tNumElements; ++e )
            {
                mEqActive.push( e );
            }
            mWorkVectorRAND2.fill( 0.0 );
            this->select_independent_elements( mEqPresent, mEqActive, mWorkVectorRAND2 );
            BELFEM_ERROR( mEqRows.size() == tNumElements,
                    "the elements of this species list occur in fixed proportions, which this solver cannot balance" );

            // Step 1 : Link variables

            // Gibbs potential at reference pressure
            Vector< real > & tMu0 = mWorkVector;

            // Gibbs potential at given pressure
            Vector< real > & tMu = mWorkVector2;

            const Vector< real > & tPsi = mWorkVectorRAND0;

            const real & tU = mWorkVectorRAND0( tNumElements );

            Matrix< real > & tA = mFormationTable;

            // System of Equations
            Matrix< real > & tM = mWorkMatrixRAND;

            Vector< real > & tRHS = mWorkVectorRAND0;

            Vector< real > & tB0 = mWorkVectorRAND1;
            Vector< real > & tB = mWorkVectorRAND2;

            Vector< real > tDeltaX = mWorkVector2;

            // Step 2 : initial computations
            // Compute Gibbs potential at reference pressure
            this->Gibbs( T, tMu0 );

            // compute mass balance constraint
            tB0 = trans( tA ) * aX;

            uint tCount = 0;

            real tNorm = 1.0;

            // avoid having zero components
            for ( uint k = 0; k < mNumberOfComponents; ++k )
            {
                if ( aX( k ) < tEpsilon )
                {
                    aX( k ) = tEpsilon;
                }
            }

            while ( tNorm > tEpsilon )
            {
                // aX holds moles per mole of input; normalize for partial pressure
                const real tTotal = sum( aX );

                for ( uint k = 0; k < mNumberOfComponents; ++k )
                {
                    tMu( k ) = tMu0( k ) + constant::Rm * T * std::log( p / gastables::gPref * aX( k ) / tTotal );
                }

                // compute mass balance constraint
                tB = trans( tA ) * aX;

                tM.fill( 0.0 );

                for ( uint i = 0; i < tNumElements; ++i )
                {
                    for ( uint j = 0; j < tNumElements; ++j )
                    {
                        for ( uint k = 0; k < mNumberOfComponents; ++k )
                        {
                            tM( i, j ) += tA( k, i ) * tA( k, j ) * aX( k );
                        }
                        tM( tNumElements, j ) = tB( j );
                    }
                    tM( i, tNumElements ) = tB( i );
                }

                tM( tNumElements, tNumElements ) = 0.0;

                for ( uint i = 0; i < tNumElements; ++i )
                {
                    tRHS( i ) = tB0( i ) - tB( i );
                    for ( uint k = 0; k < mNumberOfComponents; ++k )
                    {
                        tRHS( i ) += tA( k, i ) * aX( k ) * tMu( k ) / ( constant::Rm * T );
                    }
                }
                tRHS( tNumElements ) = dot( aX, tMu ) / ( constant::Rm * T );

                gesv( mWorkMatrixRAND, mWorkVectorRAND0, mPivotRAND );

                for ( uint k = 0; k < mNumberOfComponents; ++k )
                {
                    tDeltaX( k ) = tU - tMu( k ) / ( constant::Rm * T );
                    for ( uint i = 0; i < tNumElements; ++i )
                    {
                        tDeltaX( k ) += tA( k, i ) * tPsi( i );
                    }
                }

                real tMinDeltaX = std::abs( min( tDeltaX ));
                real tMaxDeltaX = std::abs( max( tDeltaX ));

                real tOmega = tMaxDeltaX > tMinDeltaX ? tMaxDeltaX : tMinDeltaX;
                if ( tOmega > tOmega0 )
                {
                    tOmega = 1.0 / tOmega * tOmega0;
                }
                else
                {
                    tOmega = tOmega0;
                }

                for ( uint k = 0; k < mNumberOfComponents; ++k )
                {
                    tDeltaX( k ) *= aX( k );
                }

                tNorm = norm( tDeltaX );

                aX += tOmega * tDeltaX;

                BELFEM_ERROR( tCount++ < tMaxNumIterations,
                             "To many iterations while trying to find chemical equilibrium." );
            }

            for ( uint k = 0; k < mNumberOfComponents; ++k )
            {
                if ( aX( k ) < tEpsilon )
                {
                    aX( k ) = 0.0;
                }
            }

            aX /= sum( aX );
        }
        else
        {
            aX.set_size( 1, 1.0 );
        }
    }

//------------------------------------------------------------------------------

    void
    Gas::check_equilibrium_input(
            const real T, const real p, Vector< real > & aX ) const
    {
        BELFEM_ERROR( std::isfinite( T ) && std::isfinite( p ) && T > 0.0 && p > 0.0,
                      "invalid state T = %g, p = %g", ( double ) T, ( double ) p );

        BELFEM_ERROR( aX.length() == mNumberOfComponents,
                      "%u mole fractions given for %u components",
                      ( unsigned int ) aX.length(),
                      ( unsigned int ) mNumberOfComponents );

        real tSum = 0.0;
        for ( uint k = 0; k < mNumberOfComponents; ++k )
        {
            BELFEM_ERROR( std::isfinite( aX( k ) ) && aX( k ) >= -1e-12,
                          "invalid mole fraction %g of %s", ( double ) aX( k ),
                          mComponents( k )->label().c_str() );

            if ( aX( k ) < 0.0 )
            {
                aX( k ) = 0.0;
            }
            tSum += aX( k );
        }

        BELFEM_ERROR( std::isfinite( tSum ) && tSum > 0.0,
                      "the mole fractions do not have a positive, finite sum" );
    }

//------------------------------------------------------------------------------

    real
    Gas::select_independent_elements(
            const Cell< index_t > & aSpecies,
            const Cell< index_t > & aElements,
            const Vector< real >  & aAmount )
    {
        // modified Gram-Schmidt; a dependent column's leftover amount is its violation
        const real tTolerance = 1e-8;
        const Matrix< real > & tA = mFormationTable;
        const uint tNumSpecies = aSpecies.size();

        if ( mEqBasis.n_rows() != mNumberOfComponents
             || mEqBasis.n_cols() != mElements.size() )
        {
            mEqBasis.set_size( mNumberOfComponents, mElements.size() );
            mEqBasisAmount.set_size( mElements.size() );
        }

        mEqRows.clear();
        real tViolation = 0.0;

        for ( index_t e : aElements )
        {
            const uint n = mEqRows.size();

            real tNorm = 0.0;
            for ( uint s = 0; s < tNumSpecies; ++s )
            {
                mEqBasis( s, n ) = tA( aSpecies( s ), e );
                tNorm += mEqBasis( s, n ) * mEqBasis( s, n );
            }

            real tAmount = aAmount( e );

            for ( uint j = 0; j < n; ++j )
            {
                real tProjection = 0.0;
                for ( uint s = 0; s < tNumSpecies; ++s )
                {
                    tProjection += mEqBasis( s, j ) * mEqBasis( s, n );
                }
                for ( uint s = 0; s < tNumSpecies; ++s )
                {
                    mEqBasis( s, n ) -= tProjection * mEqBasis( s, j );
                }
                tAmount -= tProjection * mEqBasisAmount( j );
            }

            real tRest = 0.0;
            for ( uint s = 0; s < tNumSpecies; ++s )
            {
                tRest += mEqBasis( s, n ) * mEqBasis( s, n );
            }

            if ( tRest > tTolerance * tTolerance * tNorm )
            {
                tRest = std::sqrt( tRest );
                for ( uint s = 0; s < tNumSpecies; ++s )
                {
                    mEqBasis( s, n ) /= tRest;
                }
                mEqBasisAmount( n ) = tAmount / tRest;
                mEqRows.push( e );
            }
            else
            {
                tViolation = std::max( tViolation, std::abs( tAmount ) );
            }
        }

        return tViolation;
    }

//------------------------------------------------------------------------------

    bool
    Gas::switch_to_components( const Cell< index_t > & aGas, const Cell< index_t > & aPresent )
    {
        const Cell< index_t > & tRows = mEqRows;
        const uint n = tRows.size();
        const uint tNumElements = mElements.size();

        // candidates: present condensed species, then gas species by amount
        mEqOrder.clear();
        for ( index_t k : aGas )
        {
            mEqOrder.push( k );
            for ( uint j = mEqOrder.size() - 1; j > 0 && mEqAmount( mEqOrder( j ) ) > mEqAmount( mEqOrder( j - 1 ) ); --j )
            {
                std::swap( mEqOrder( j ), mEqOrder( j - 1 ) );
            }
        }

        // columns 0 .. n-1: orthonormalized components; n .. 2n-1: inverse of the component matrix
        mEqSwitch.set_size( n, 2 * n );
        mEqComponents.clear();

        const uint tNumCandidates = aPresent.size() + mEqOrder.size();
        for ( uint m = 0; m < tNumCandidates && mEqComponents.size() < n; ++m )
        {
            const index_t k = m < aPresent.size() ? aPresent( m ) : mEqOrder( m - aPresent.size() );
            const uint c = mEqComponents.size();

            real tNorm = 0.0;
            for ( uint i = 0; i < n; ++i )
            {
                mEqSwitch( i, c ) = mEqTable( k, tRows( i ) );
                tNorm += mEqSwitch( i, c ) * mEqSwitch( i, c );
            }
            for ( uint j = 0; j < c; ++j )
            {
                real tProjection = 0.0;
                for ( uint i = 0; i < n; ++i )
                {
                    tProjection += mEqSwitch( i, j ) * mEqSwitch( i, c );
                }
                for ( uint i = 0; i < n; ++i )
                {
                    mEqSwitch( i, c ) -= tProjection * mEqSwitch( i, j );
                }
            }
            real tRest = 0.0;
            for ( uint i = 0; i < n; ++i )
            {
                tRest += mEqSwitch( i, c ) * mEqSwitch( i, c );
            }
            if ( tRest > 1e-16 * tNorm )
            {
                tRest = std::sqrt( tRest );
                for ( uint i = 0; i < n; ++i )
                {
                    mEqSwitch( i, c ) /= tRest;
                }
                mEqComponents.push( k );
            }
        }

        if ( mEqComponents.size() < n )
        {
            return false;
        }

        // Gauss-Jordan on [ M | I ], M( i, c ) = element tRows( i ) of component c
        for ( uint i = 0; i < n; ++i )
        {
            for ( uint c = 0; c < n; ++c )
            {
                mEqSwitch( i, c ) = mEqTable( mEqComponents( c ), tRows( i ) );
                mEqSwitch( i, n + c ) = i == c ? 1.0 : 0.0;
            }
        }
        for ( uint c = 0; c < n; ++c )
        {
            uint tPivot = c;
            for ( uint i = c + 1; i < n; ++i )
            {
                if ( std::abs( mEqSwitch( i, c ) ) > std::abs( mEqSwitch( tPivot, c ) ) )
                {
                    tPivot = i;
                }
            }
            for ( uint j = 0; j < 2 * n; ++j )
            {
                std::swap( mEqSwitch( c, j ), mEqSwitch( tPivot, j ) );
            }
            const real tDiagonal = mEqSwitch( c, c );
            if ( ! ( std::abs( tDiagonal ) > 1e-8 ) )
            {
                return false;
            }
            for ( uint j = 0; j < 2 * n; ++j )
            {
                mEqSwitch( c, j ) /= tDiagonal;
            }
            for ( uint i = 0; i < n; ++i )
            {
                if ( i != c )
                {
                    const real tFactor = mEqSwitch( i, c );
                    for ( uint j = 0; j < 2 * n; ++j )
                    {
                        mEqSwitch( i, j ) -= tFactor * mEqSwitch( c, j );
                    }
                }
            }
        }

        // a species' coefficients over the components; stoichiometry is rational, and the exact
        // zeros of the major species in the other balances are what removes the singularity
        mEqFeed = mEqElements;

        real tMaxElement = 0.0;
        for ( uint e = 0; e < tNumElements; ++e )
        {
            tMaxElement = std::max( tMaxElement, std::abs( mEqFeed( e ) ) );
        }

        for ( uint k = 0; k <= mNumberOfComponents; ++k )
        {
            const bool tIsFeed = k == mNumberOfComponents;

            // the left half is free again: column 0 holds the transformed row
            for ( uint c = 0; c < n; ++c )
            {
                real tValue = 0.0;
                for ( uint i = 0; i < n; ++i )
                {
                    tValue += mEqSwitch( c, n + i )
                              * ( tIsFeed ? mEqFeed( tRows( i ) ) : mEqTable( k, tRows( i ) ) );
                }
                mEqSwitch( c, 0 ) = tValue;
            }

            if ( tIsFeed )
            {
                mEqElements.fill( 0.0 );
                for ( uint c = 0; c < n; ++c )
                {
                    mEqElements( tRows( c ) ) = std::abs( mEqSwitch( c, 0 ) ) < 1e-14 * tMaxElement
                                                ? 0.0 : mEqSwitch( c, 0 );
                }
            }
            else
            {
                for ( uint e = 0; e < tNumElements; ++e )
                {
                    mEqTable( k, e ) = 0.0;
                }
                for ( uint c = 0; c < n; ++c )
                {
                    const real tRational = std::round( 24.0 * mEqSwitch( c, 0 ) ) / 24.0;
                    mEqTable( k, tRows( c ) ) = std::abs( mEqSwitch( c, 0 ) - tRational ) < 1e-10
                                                ? tRational : mEqSwitch( c, 0 );
                }
            }
        }

        return true;
    }

//------------------------------------------------------------------------------

    void
    Gas::compute_equilibrium_condensed(
            const real T, const real p, Vector< real > & aX )
    {
        // Gordon and McBride 1994, NASA RP-1311 part I, Eqs. (2.18), (2.24) - (2.26), (3.1) - (3.7)

        const uint tNumElements = mElements.size();

        mEqTable = mFormationTable;
        const Matrix< real > & tA = mEqTable;   // species x element

        const real tSum = sum( aX );

        if ( mEqAmount.length() != mNumberOfComponents )
        {
            mEqAmount.set_size( mNumberOfComponents, 0.0 );
            mEqLog.set_size( mNumberOfComponents, 0.0 );
            mEqDelta.set_size( mNumberOfComponents, 0.0 );
            mEqPotential.set_size( mNumberOfComponents, 0.0 );
            mEqStandard.set_size( mNumberOfComponents, 0.0 );
            mEqElements.set_size( tNumElements, 0.0 );
            mEqMultiplier.set_size( tNumElements, 0.0 );
        }

        real tMaxElement = 0.0;
        for ( uint e = 0; e < tNumElements; ++e )
        {
            real tAmount = 0.0;
            for ( uint k = 0; k < mNumberOfComponents; ++k )
            {
                tAmount += tA( k, e ) * aX( k ) / tSum;
            }
            mEqElements( e ) = tAmount;
            tMaxElement = std::max( tMaxElement, std::abs( tAmount ) );
        }

        // participating species need all elements present; condensed species also need data at T
        Cell< index_t > & tGas = mEqGas;
        Cell< index_t > & tSolid = mEqSolid;
        Cell< index_t > & tElements = mEqActive;
        Cell< index_t > & tPresent = mEqPresent;
        tGas.clear();
        tSolid.clear();
        tElements.clear();
        tPresent.clear();

        for ( uint e = 0; e < tNumElements; ++e )
        {
            BELFEM_ERROR( mEqElements( e ) == 0.0
                          || mEqElements( e ) > 1e-12 * tMaxElement,
                    "the amount of element %s is too small to be balanced; remove it from the input",
                    mElementNames( e ).c_str() );

            if ( mEqElements( e ) > 0.0 )
            {
                tElements.push( e );
            }
        }

        for ( uint k = 0; k < mNumberOfComponents; ++k )
        {
            bool tPossible = true;
            for ( uint e = 0; e < tNumElements; ++e )
            {
                if ( tA( k, e ) != 0.0 && ! ( mEqElements( e ) > 0.0 ) )
                {
                    tPossible = false;
                }
            }

            if ( ! mComponents( k )->is_condensed() )
            {
                if ( tPossible )
                {
                    tGas.push( k );
                }
            }
            else
            {
                for ( index_t j : mCondensed )
                {
                    bool tSame = j != k;
                    for ( uint e = 0; e < tNumElements && tSame; ++e )
                    {
                        tSame = tA( j, e ) == tA( k, e );
                    }
                    BELFEM_ERROR( ! tSame,
                            "two condensed phases of one substance ( %s, %s ) are not supported",
                            mComponents( j )->label().c_str(),
                            mComponents( k )->label().c_str() );
                }

                if ( tPossible && mComponents( k )->in_data_range( T ) )
                {
                    tSolid.push( k );
                }
            }
        }

        for ( index_t e : tElements )
        {
            bool tCarried = false;
            for ( index_t k : tGas )
            {
                tCarried = tCarried || tA( k, e ) > 0.0;
            }
            BELFEM_ERROR( tCarried, "no gas species carries the element %s",
                          mElementNames( e ).c_str() );
        }

        // mEqPresent is scratch until the iteration starts
        for ( index_t k : tGas )
        {
            tPresent.push( k );
        }
        for ( index_t k : tSolid )
        {
            tPresent.push( k );
        }
        const real tViolation = this->select_independent_elements(
                tPresent, tElements, mEqElements );
        tPresent.clear();

        BELFEM_ERROR( tViolation <= 1e-10 * tMaxElement,
                "the element amounts do not match the fixed proportions of the species that take part" );

        const Cell< index_t > & tRows = mEqRows;

        this->Gibbs( T, mEqStandard );
        mEqStandard /= constant::Rm * T;

        const real tLogP = std::log( p / gastables::gPref );
        const real tFloor = -46.0;                       // ln( n_j / n )
        const real tSize = 18.420681;                    // SIZE, p. 14
        const real tTolerance = 1e-10;

        real tN = 1.0;
        mEqAmount.fill( 0.0 );

        for ( index_t k : tGas )
        {
            mEqAmount( k ) = tN / tGas.size();
            mEqLog( k ) = std::log( mEqAmount( k ) );
        }

        for ( index_t k : tSolid )
        {
            if ( aX( k ) > 0.0 )
            {
                tPresent.push( k );
                mEqAmount( k ) = aX( k ) / tSum;
            }
        }

        const uint tNumRows = tRows.size();
        uint tPhaseChanges = 0;
        bool tSwitched = false;

        // fixed size; rows from tDim on are identity
        const uint tMaxDim = tNumElements + mCondensed.size() + 1;

        if ( mEqRHS.length() != tMaxDim )
        {
            mEqMatrix.set_size( tMaxDim, tMaxDim );
            mEqRHS.set_size( tMaxDim );
            mEqPivot.set_size( tMaxDim );
        }

        while ( true )
        {
            const uint tDim = tNumRows + tPresent.size() + 1;

            uint tCount = 0;
            bool tConverged = false;

            while ( ! tConverged )
            {
                real tGasSum = 0.0;
                for ( index_t k : tGas )
                {
                    mEqPotential( k ) = mEqStandard( k ) + mEqLog( k )
                                        - std::log( tN ) + tLogP;
                    tGasSum += mEqAmount( k );
                }

                mEqMatrix.fill( 0.0 );
                mEqRHS.fill( 0.0 );

                for ( uint i = tDim; i < tMaxDim; ++i )
                {
                    mEqMatrix( i, i ) = 1.0;
                }

                // element balances, Eq. (2.24)
                for ( uint i = 0; i < tNumRows; ++i )
                {
                    const index_t e = tRows( i );

                    for ( uint j = 0; j < tNumRows; ++j )
                    {
                        const index_t f = tRows( j );
                        for ( index_t k : tGas )
                        {
                            mEqMatrix( i, j ) += tA( k, e ) * tA( k, f ) * mEqAmount( k );
                        }
                    }

                    mEqRHS( i ) = mEqElements( e );

                    for ( index_t k : tGas )
                    {
                        mEqMatrix( i, tDim - 1 ) += tA( k, e ) * mEqAmount( k );
                        mEqRHS( i ) += tA( k, e ) * mEqAmount( k )
                                       * ( mEqPotential( k ) - 1.0 );
                    }

                    for ( uint c = 0; c < tPresent.size(); ++c )
                    {
                        mEqMatrix( i, tNumRows + c ) = tA( tPresent( c ), e );
                        mEqRHS( i ) -= tA( tPresent( c ), e ) * mEqAmount( tPresent( c ) );
                    }
                }

                // condensed species, Eq. (2.25)
                for ( uint c = 0; c < tPresent.size(); ++c )
                {
                    for ( uint j = 0; j < tNumRows; ++j )
                    {
                        mEqMatrix( tNumRows + c, j ) = tA( tPresent( c ), tRows( j ) );
                    }
                    mEqRHS( tNumRows + c ) = mEqStandard( tPresent( c ) );
                }

                // gas moles, Eq. (2.26)
                for ( uint j = 0; j < tNumRows; ++j )
                {
                    for ( index_t k : tGas )
                    {
                        mEqMatrix( tDim - 1, j ) += tA( k, tRows( j ) ) * mEqAmount( k );
                    }
                }
                mEqMatrix( tDim - 1, tDim - 1 ) = tGasSum - tN;
                mEqRHS( tDim - 1 ) = tN - tGasSum;
                for ( index_t k : tGas )
                {
                    mEqRHS( tDim - 1 ) += mEqAmount( k ) * mEqPotential( k );
                }

                const int_t tInfo = gesv( mEqMatrix, mEqRHS, mEqPivot, false );

                // two balances that differ only by species at the floor, adapted from Gordon and McBride 1994, §3.6
                if ( tInfo > 0 && ! tSwitched && this->switch_to_components( tGas, tPresent ) )
                {
                    tSwitched = true;
                    tCount = 0;
                    continue;
                }

                BELFEM_ERROR( tInfo == 0,
                        "singular equilibrium system ( dependent set of condensed species? )" );

                mEqMultiplier.fill( 0.0 );
                for ( uint j = 0; j < tNumRows; ++j )
                {
                    mEqMultiplier( tRows( j ) ) = mEqRHS( j );
                }

                const real tDeltaN = mEqRHS( tDim - 1 );

                // Eq. (2.18), step length
                real tLimit = 5.0 * std::abs( tDeltaN );
                real tLambda2 = 1.0;

                for ( index_t k : tGas )
                {
                    real tDelta = tDeltaN - mEqPotential( k );
                    for ( index_t e : tElements )
                    {
                        tDelta += tA( k, e ) * mEqMultiplier( e );
                    }
                    mEqDelta( k ) = tDelta;

                    const real tRatio = mEqLog( k ) - std::log( tN );

                    if ( tRatio > -tSize )
                    {
                        tLimit = std::max( tLimit, std::abs( tDelta ) );
                    }
                    else if ( tDelta >= 0.0 && tDelta != tDeltaN )
                    {
                        tLambda2 = std::min( tLambda2,
                                std::abs( ( -tRatio - 9.2103404 ) / ( tDelta - tDeltaN ) ) );
                    }
                }

                real tLambda = std::min( 1.0, tLambda2 );
                if ( tLimit > 0.0 )
                {
                    tLambda = std::min( tLambda, 2.0 / tLimit );
                }

                // Eq. (3.5)
                real tTotal = 0.0;
                for ( index_t k : tGas )
                {
                    tTotal += mEqAmount( k );
                }
                for ( index_t k : tPresent )
                {
                    tTotal += std::abs( mEqAmount( k ) );
                }

                real tError = tN * std::abs( tDeltaN ) / tTotal;
                for ( index_t k : tGas )
                {
                    tError = std::max( tError,
                            mEqAmount( k ) * std::abs( mEqDelta( k ) ) / tTotal );
                }
                for ( uint c = 0; c < tPresent.size(); ++c )
                {
                    tError = std::max( tError,
                            std::abs( mEqRHS( tNumRows + c ) ) / tTotal );
                }

                // update, Eq. (3.4)
                tN *= std::exp( tLambda * tDeltaN );

                real tNewGas = 0.0;
                for ( index_t k : tGas )
                {
                    mEqLog( k ) = std::max( mEqLog( k ) + tLambda * mEqDelta( k ),
                                            std::log( tN ) + tFloor );
                    mEqAmount( k ) = std::exp( mEqLog( k ) );
                    tNewGas += mEqAmount( k );
                }
                for ( uint c = 0; c < tPresent.size(); ++c )
                {
                    mEqAmount( tPresent( c ) ) += tLambda * mEqRHS( tNumRows + c );
                }

                BELFEM_ERROR( std::isfinite( tN ) && std::isfinite( tNewGas ),
                        "the equilibrium iteration diverged" );
                BELFEM_ERROR( tNewGas > 1e-10 * tTotal,
                        "no gas phase is left in the equilibrium mixture" );

                // Eq. (3.6a)
                real tResidual = 0.0;
                for ( index_t e : tElements )
                {
                    real tBalance = mEqElements( e );
                    for ( index_t k : tGas )
                    {
                        tBalance -= tA( k, e ) * mEqAmount( k );
                    }
                    for ( index_t k : tPresent )
                    {
                        tBalance -= tA( k, e ) * mEqAmount( k );
                    }
                    tResidual = std::max( tResidual, std::abs( tBalance ) );
                }

                tConverged = tError <= tTolerance
                             && tResidual <= tTolerance * tMaxElement;

                BELFEM_ERROR( tConverged || ++tCount < 200,
                        "To many iterations while trying to find chemical equilibrium." );
            }

            // Eq. (3.7): drop the most negative condensed species, else add the one lowering Gibbs energy most
            index_t tWorst = BELFEM_UINT_MAX;
            real tValue = 0.0;

            for ( uint c = 0; c < tPresent.size(); ++c )
            {
                if ( mEqAmount( tPresent( c ) ) < tValue )
                {
                    tValue = mEqAmount( tPresent( c ) );
                    tWorst = c;
                }
            }

            if ( tWorst != BELFEM_UINT_MAX )
            {
                mEqAmount( tPresent( tWorst ) ) = 0.0;
                for ( uint c = tWorst; c + 1 < tPresent.size(); ++c )
                {
                    tPresent( c ) = tPresent( c + 1 );
                }
                tPresent.pop();
            }
            else
            {
                tValue = -tTolerance;

                for ( index_t k : tSolid )
                {
                    bool tIsPresent = false;
                    for ( index_t j : tPresent )
                    {
                        tIsPresent = tIsPresent || j == k;
                    }

                    if ( ! tIsPresent )
                    {
                        real tTest = mEqStandard( k );
                        for ( index_t e : tElements )
                        {
                            tTest -= tA( k, e ) * mEqMultiplier( e );
                        }
                        if ( tTest < tValue )
                        {
                            tValue = tTest;
                            tWorst = k;
                        }
                    }
                }

                if ( tWorst == BELFEM_UINT_MAX )
                {
                    break;
                }

                tPresent.push( tWorst );
            }

            BELFEM_ERROR( ++tPhaseChanges <= 4 * mNumberOfComponents,
                    "the set of condensed species does not settle" );
        }

        if ( tSwitched )
        {
            // the iteration converged on the component balances; check the element balances
            for ( index_t e : tElements )
            {
                real tBalance = mEqFeed( e );
                for ( index_t k : tGas )
                {
                    tBalance -= mFormationTable( k, e ) * mEqAmount( k );
                }
                for ( index_t k : tPresent )
                {
                    tBalance -= mFormationTable( k, e ) * mEqAmount( k );
                }
                BELFEM_ERROR( std::abs( tBalance ) <= tTolerance * tMaxElement,
                        "the element balances are not met after the switch to components" );
            }
        }

        real tTotal = 0.0;
        for ( index_t k : tGas )
        {
            tTotal += mEqAmount( k );
        }
        for ( index_t k : tPresent )
        {
            tTotal += mEqAmount( k );
        }

        aX.fill( 0.0 );

        for ( index_t k : tGas )
        {
            // species at the floor are absent
            if ( mEqLog( k ) - std::log( tN ) > tFloor + 1e-6 )
            {
                aX( k ) = mEqAmount( k ) / tTotal;
            }
        }
        for ( index_t k : tPresent )
        {
            aX( k ) = mEqAmount( k ) / tTotal;
        }

        aX /= sum( aX );
    }

//------------------------------------------------------------------------------

    void
    Gas::remix_to_equilibrium( const real T, const real p,
                               bool aRemixHeat,
                               bool aRemixTransport )
    {
        if( mNumberOfComponents > 1 )
        {
            this->compute_equilibrium( T, p, mMolarFractions );
            this->remix( mMolarFractions, aRemixHeat, aRemixTransport );
        }
    }

//------------------------------------------------------------------------------

    real
    Gas::mu_dep( const real & mu, const real T, const real p ) const
    {
        real tMuMax = 10.0 * mu;

        real tTr = T / mTcrit;
        real tPr = p / mPcrit;

        // help magnitude ( see Eq. 88 )
        real tX = ( 0.807 * std::pow( tTr, 0.618 )
                    - 0.357 * std::exp( -0.449 * tTr )
                    + 0.34 * std::exp( -4.058 * tTr )
                    + 0.018 ) * 1e-7;

        real tFid = mu * mXi / tX;

        if ( tTr < 1.0 )
        {
            real tA = 3.262 + 14.98 * std::pow( tPr, 5.508 );
            real tB = 1.39 + 5.746 * tPr;
            real tZ2 = 0.6 + 0.76 * std::pow( tPr, tA )
                       + ( 6.99 * std::pow( tPr, tB ) - 0.6 )
                         * ( 1.0 - tTr );

            if ( tZ2 > BELFEM_REAL_MAX)
            {
                return tMuMax;
            }
            else
            {
                real tFp = 1.0 + ( tFid - 1.0 ) * std::pow(( tZ2 * tFid ) /
                                                           ( mXi * mu ), -3 );
                return std::min( 1.0e-7 * tZ2 * tFp / mXi - mu, tMuMax );
            }
        }
        else
        {
            real tA = 0.001245 / tTr * std::exp( 5.1726 * std::pow( tTr, -0.3286 ));
            real tB = tA * ( 1.6553 * tTr - 1.2723 );
            real tC = 0.4489 / tTr * std::exp( 3.0578 * std::pow( tTr, -37.7332 ));
            real tD = 1.7368 / tTr * std::exp( 2.231 * std::pow( tTr, -7.6351 ));
            real tE = 1.3088;
            real tF = 0.9425 * std::exp( -0.1853 * std::pow( tTr, 0.4489 ));

            real tZ2 = 1.0 + ( tA * std::pow( tPr, tE )) /
                             ( tB * std::pow( tPr, tF ) + 1.0 / ( 1.0 + tC * std::pow( tPr, tD )));

            real tFp = ( 1.0 + ( tFid - 1 ) * std::pow( tZ2, 3 )) / tFid;

            return std::min( mu * tZ2 * tFp - mu, tMuMax );

        }
    }

//----------------------------------------------------------------------------

    real
    Gas::lambda_dep( const real T, const real p ) const
    {
        real tX = mVcrit / mEoS->v( T, p );

        // extrapolated from
        // 10.1002/aic.690100114 Fig 2
        real tC1 = 6.6224e-9;
        real tC2 = 4.079e-9;
        real tC3 = 1.992e-9;
        real tC4 = -1.5328e-9;
        real tC5 = 0.47344e-9;

        return tX * ( tC1 + tX * ( tC2 + tX * ( tC3 + tX * ( tC4 + tX * tC5 )))) / mGamma;
    }

//------------------------------------------------------------------------------

    real
    Gas::T_from_h( const real & h, const real p ) const
    {
        real tTref ;

        if( this->is_idgas() )
        {
            tTref = gastables::gTref ;
        }
        else
        {
            tTref = mTcrit ;
        }

        real tHref = this->h( tTref, p );

        real tCp = this->cp( tTref, p );

        real T = ( h - tHref ) / tCp + tTref;

        uint tCount = 0;

        real tT = 1;

        real tOmega = 0.95;

        T = std::max( std::min( T, 6000.0 ), 200.0 );

        while( std::abs( tT - T ) > BELFEM_EPSILON_T  )
        {
            tT = T;

            T -= tOmega * ( this->h( T, p ) - h ) / this->cp( T, p );

            if( tCount++ == 100 )
            {
                // fallback: bisection over the full table range
                // ( h is monotone in T since cp > 0 )
                real tT0 = gastables::gDeltaT;
                real tT1 = gastables::gTmax;

                real tF0 = this->h( tT0, p ) - h ;

                // without a sign change the bisection would silently
                // converge to an endpoint
                BELFEM_ERROR( tF0 * ( this->h( tT1, p ) - h ) <= 0.0,
                        "T_from_h: enthalpy h=%12.3f at p=%12.3f is outside the table range",
                        h, p );

                while( std::abs( tT0 - tT1 ) > BELFEM_EPSILON_T )
                {
                    T = 0.5 * ( tT0 + tT1 );

                    real tF = this->h( T, p ) - h;

                    if( tF0 * tF >= 0 )
                    {
                        tT0 = T;
                        tF0 = tF;
                    }
                    else
                    {
                        tT1 = T;
                    }

                    BELFEM_ERROR( tCount++ < 1000,
                                 "T_from_h did not converge for h=%12.3f, p=%12.3f",
                                 h, p );

                }

                break;
            }

           BELFEM_ERROR( tCount < 1000,
                    "T_from_h did not converge for h=%12.3f, p=%12.3f",
                    h, p );
        }

        return T;
    }

//------------------------------------------------------------------------------

    real
    Gas::isen_T( const real T0, const real p0, const real p1 ) const
    {
        real T1 = T0 * std::pow( p1 / p0, this->R( T0, p0 ) / this->cp( T0, p0 ));

        real tS = this->s( T0, p0 );

        real tT1 = 0.0;

        uint tCount = 0;

        real tDeltaT ;

        while ( std::abs( tT1 - T1 ) > BELFEM_EPSILON_T )
        {
            tT1 = T1;
            tDeltaT = ( this->s( T1, p1 ) - tS ) / this->dsdT( T1, p1 ) ;

            if( T1 - tDeltaT < 15.0 )
            {
                tDeltaT = T1 - 15.0 ;
            }
            T1 -= 0.9 * tDeltaT ;

            ++tCount;

            BELFEM_ERROR( tCount < 1000,
                         "Too many iterations for isen_T ( T0=%f, p0=%f, p1=%f)",
                         ( float ) T0, ( float ) p0, ( float ) p1 );
        }

        return T1;
    }

// -----------------------------------------------------------------------------

    real
    Gas::isen_p( const real T0, const real p0, const real T1 ) const
    {
        real p1 = p0 * std::pow( T1 / T0, this->idgas_cp( T0, p0 ) / this->R( T0, p0 ) );

        real tS = this->s( T0, p0 );

        real tP1 = 0.0;

        uint tCount = 0;

        while ( std::abs( tP1 - p1 ) > BELFEM_EPSILON_P )
        {
            tP1 = p1;
            p1 -= ( this->s( T1, p1 ) - tS ) / this->dsdp( T1, p1 );

            ++tCount;

            BELFEM_ERROR( tCount < 1000,
                         "Too many iterations for isen_p ( T0=%f, p0=%f, T1=%f)",
                         ( float ) T0, ( float ) p0, ( float ) T1 );
        }

        return p1;
    }

// -----------------------------------------------------------------------------

    void
    Gas::total( const real T, const real p, const real & u,
                real & aTt, real & aPt ) const
    {
        real tTmax = gastables::gTmax - BELFEM_EPSILON_T ;

        real tCp = this->idgas_cp( T, p );

        real tR = this->R( T, p );

        real tGamma = tCp / ( tCp - tR );

        real tC = std::sqrt( tGamma * tR * T );

        real tMa = u / tC;

        Vector<real> & tX = mTotalX ;

        real & tTt = tX( 0 );
        real & tPt = tX( 1 );

        Vector<real> & tF = mTotalF ;
        tF.fill( 1.0 );

        Matrix<real> & tJ = mTotalJacobian ;

        Vector< int_t > & tPivot = mTotalPivot ;

        tTt = std::min( T * ( 1.0 + 0.5 * ( tGamma - 1.0 ) * tMa * tMa ), tTmax -100.0 );

        tPt = p * std::pow( tTt / T, tCp / tR );

        real tS = this->s( T, p );

        real tH = this->h( T, p ) + 0.5 * u * u;

        uint tCount = 0;

        aTt = 0.0;
        aPt = 0.0;

        real tOmega0 = 0.99 ;
        real tOmega1;
        real tOmega ;

        while ( true )
        {
            aTt = tX( 0 );
            aPt = tX( 1 );

            tF( 0 ) = ( this->h( tTt, tPt ) - tH );
            tF( 1 ) = this->s( tTt, tPt ) - tS;

            tJ( 0, 0 ) = this->cp( tTt, tPt );
            tJ( 1, 0 ) = this->dsdT( tTt, tPt );
            tJ( 0, 1 ) = this->dhdp( tTt, tPt );
            tJ( 1, 1 ) = this->dsdp( tTt, tPt );

            gesv( tJ, tF, tPivot );

            tOmega1 = 0.9 * std::abs( ( tX( 0 ) - tTmax ) / tF( 0 ) );

            tOmega = tOmega1 < tOmega0 ? tOmega1 : tOmega0 ;

            tX -= tOmega * tF;

            ++tCount;

            BELFEM_ERROR( tCount < 1000, "Infinite loop at total state calculation" );

            tOmega0 *= 0.99 ;

            if ( std::abs( tTt - aTt ) < BELFEM_EPSILON_T &&
                 std::abs( tPt - aPt ) < BELFEM_EPSILON_P )
            {
                aTt = tX( 0 );
                aPt = tX( 1 );
                break;
            }
        }

    }

//------------------------------------------------------------------------------

    real
    Gas::area_mach( const real Ma, const real k ) const
    {
        return std::pow( ( 1.0 + 0.5 * ( k - 1.0 ) * Ma * Ma )
                         * 2.0 / ( k + 1.0 ),
                         0.5 * ( k + 1.0 ) / ( k - 1.0 ) ) / Ma ;
    }

//------------------------------------------------------------------------------

    void
    Gas::area_guess(
            const real   T1,
            const real   p1,
            const real   Ma1,
            const real & A1,
            const real & A2,
            const bool   aSupersonic,
                  real & T2,
                  real & p2,
                  real & u2 ) const
    {
        // the guess is a frozen gamma ideal gas, the Newton that follows does
        // the real gas work
        real k = this->gamma( T1, p1 );

        // outlet area, referenced to the sonic area of the inlet
        real tTarget = this->area_mach( Ma1, k ) * A2 / A1 ;

        // bracket the root. A/A* is monotonic on either side of Ma = 1, falling
        // below and rising above, so the branch fixes which end moves
        real tLow  = aSupersonic ?  1.0 : 1e-6 ;
        real tHigh = aSupersonic ? 50.0 :  1.0 ;

        // the open end of the bracket has to reach past the target, otherwise
        // the bisection pins itself to it and returns a guess that is not one
        BELFEM_ERROR( this->area_mach( aSupersonic ? tHigh : tLow, k ) >= tTarget,
                     "Area ratio A2/A1=%12.3f is outside the bracket of the area relation",
                     A2 / A1 );

        real Ma2 = 0.5 * ( tLow + tHigh );

        uint tCount = 0 ;

        while ( tHigh - tLow > BELFEM_EPSILON * tHigh )
        {
            Ma2 = 0.5 * ( tLow + tHigh );

            if ( ( this->area_mach( Ma2, k ) > tTarget ) == aSupersonic )
            {
                tHigh = Ma2 ;
            }
            else
            {
                tLow = Ma2 ;
            }

            ++tCount ;

            BELFEM_ERROR( tCount < 100,
                         "Bisection of the area relation did not close for A2/A1=%12.3f",
                         A2 / A1 );
        }

        real tTt = T1 * ( 1.0 + 0.5 * ( k - 1.0 ) * Ma1 * Ma1 );

        T2 = tTt / ( 1.0 + 0.5 * ( k - 1.0 ) * Ma2 * Ma2 );
        p2 = p1 * std::pow( T2 / T1, k / ( k - 1.0 ) );
        u2 = Ma2 * std::sqrt( k * this->R( T1, p1 ) * T2 );
    }

//------------------------------------------------------------------------------

    void
    Gas::isentropic_duct(
            const real & aMass,
            const real & aEntropy,
            const real & aEnergy,
            const real & A2,
                  real & T2,
                  real & p2,
                  real & u2 ) const
    {
        const real tOmega = 0.9 ;

        Matrix< real > & tJ = mFlowJacobian ;
        Vector< real > & tF = mFlowResidual ;

        uint tCount = 0 ;

        // datum-free scale of the energy row, like R for the entropy row
        const real tEnergyScale = this->cp( T2, p2 ) * T2 + 0.5 * u2 * u2 ;

        while ( true )
        {
            real tV2 = this->v( T2, p2 );

            // RHS. the entropy row is scaled with R and not with the entropy
            // itself, so that the tolerance does not depend on where the
            // entropy scale is anchored
            tF( 0 ) = ( u2 * A2 / tV2 - aMass ) / aMass ;
            tF( 1 ) = ( this->s( T2, p2 ) - aEntropy ) / mR ;
            tF( 2 ) = ( this->h( T2, p2 ) + 0.5 * u2 * u2 - aEnergy ) / tEnergyScale ;

            if ( norm( tF ) < 1.0e-10 )
            {
                break ;
            }

            // Jacobian Terms

            // d(mass)/dT
            tJ( 0, 0 ) = -A2 * u2 * this->alpha( T2, p2 ) / ( tV2 * aMass );

            // d(entropy)/dT
            tJ( 1, 0 ) = this->dsdT( T2, p2 ) / mR ;

            // d(energy)/dT
            tJ( 2, 0 ) = this->cp( T2, p2 ) / tEnergyScale ;

            // d(mass)/dP
            // d( 1/v )/dp = +kappa/v, since kappa = -( 1/v ) ( dv/dp )_T
            tJ( 0, 1 ) = this->kappa( T2, p2 ) * A2 * u2 / ( tV2 * aMass );

            // d(entropy)/dP
            tJ( 1, 1 ) = this->dsdp( T2, p2 ) / mR ;

            //  d(energy)/dP
            tJ( 2, 1 ) = this->dhdp( T2, p2 ) / tEnergyScale ;

            // d(mass)/du
            tJ( 0, 2 ) = A2 / ( tV2 * aMass );

            // d(entropy)/du
            tJ( 1, 2 ) = 0.0 ;

            // d(energy)/du
            tJ( 2, 2 ) = u2 / tEnergyScale ;

            gesv( tJ, tF, mFlowPivot );

            T2 -= tOmega * tF( 0 );
            p2 -= tOmega * tF( 1 );
            u2 -= tOmega * tF( 2 );

            ++tCount ;

            BELFEM_ERROR( tCount < 100,
                         "Too many iterations for A2=%12.3f, T2=%12.3f, p2=%12.3f, u2=%12.3f",
                         A2,
                         T2,
                         p2,
                         u2 );
        }
    }

//------------------------------------------------------------------------------
    bool
    Gas::expand(
            const real & A1,
            const real T1,
            const real p1,
            const real & u1,
            const real & A2,
                  real & T2,
                  real & p2,
                  real & u2 ) const
    {
        // u1 may alias u2
        const real tU1 = u1;

        T2 = T1;
        p2 = p1;
        u2 = tU1;

        if( std::abs( A1 - A2 ) < BELFEM_EPSILON )
        {
            return true;
        }
        else
        {
            BELFEM_ERROR( A2 > A1,
                         "expand needs A2 >= A1, use compress for a narrowing duct ( A1=%12.3f, A2=%12.3f )",
                         A1,
                         A2 );

            real tOmega = 0.9;

            real tMass = this->rho( T1, p1 ) * tU1 * A1;

            real tMomentum = tMass * tU1 + p1 * A2; // <-- A2, not A1 !

            real tEntropy = this->s( T1, p1 );

            real tEnergy = this->h( T1, p1 ) + 0.5 * tU1 * tU1;

            // datum-free scale of the energy row
            const real tEnergyScale = this->cp( T1, p1 ) * T1 + 0.5 * tU1 * tU1;


            real tMa1 = tU1 / this->c( T1, p1 );

            Vector<real> & tF = mFlowResidual;
            tF.fill( 0.0 );

            Matrix<real> & tJ = mFlowJacobian;

            Vector< int_t > & tPivot = mFlowPivot;

            real tV2;

            uint tCount = 0;

            real tError = 1.0;

            if( tMa1 <= 1.0 )
            {
                real tK = this->gamma( T1, p1 );
                real tCp = this->cp( T1, p1 );

                // Rist: Dynamik Realer Gase, Kap. 9.1.1

                // Eq. ( 9.15 )
                u2 = tU1 * ( tK * tMa1 * tMa1 + A2 / A1 -
                   std::sqrt( std::pow( tMa1 * tMa1 - 1.0, 2 )
                   + ( A2 / A1 - 1.0 ) *
                     ( 1.0 + 2.0 * tK * tMa1 * tMa1 + A2 / A1 ) ) ) /
                     ( ( tK + 1.0 ) * tMa1 * tMa1 );

                real tHt = tCp * T1 + 0.5 * tU1 * tU1;

                T2 = ( tHt - 0.5 * u2 * u2 ) / tCp;
                p2 = ( tMass * ( tU1 - u2 ) + p1 * A2 ) / A2;

                while ( tError > 1e-6 )
                {
                    T2 -= tOmega * tF( 0 );
                    p2 -= tOmega * tF( 1 );
                    u2 -= tOmega * tF( 2 );

                    tV2 = this->v( T2, p2 );

                    // Jacobian Terms

                    // d(mass)/dT
                    tJ( 0, 0 ) = -A2 * u2 * this->alpha( T2, p2 ) / ( tV2 * tMass );

                    // d(momentum)/dT
                    tJ( 1, 0 ) = tJ( 0, 0 ) * u2 * tMass / tMomentum;

                    // d(energy)/dT
                    tJ( 2, 0 ) = this->cp( T2, p2 ) / tEnergyScale;

                    // d(mass)/dP
                    // d( 1/v )/dp = +kappa/v, since kappa = -( 1/v ) ( dv/dp )_T
                    tJ( 0, 1 ) = this->kappa( T2, p2 ) * A2 * u2 / ( tV2 * tMass );

                    // d(momentum)/dP
                    tJ( 1, 1 ) = ( A2 + u2 * tJ( 0, 1 ) * tMass ) / tMomentum;

                    //  d(energy)/dP
                    tJ( 2, 1 ) = this->dhdp( T2, p2 ) / tEnergyScale;

                    // d(mass)/du
                    tJ( 0, 2 ) = A2 / ( tV2 * tMass );

                    // d(momentum)/du
                    tJ( 1, 2 ) = 2.0 * u2 * tJ( 0, 2 ) * tMass / tMomentum;

                    // d(energy)/du
                    tJ( 2, 2 ) = u2 / tEnergyScale;

                    tF( 0 ) = ( u2 * A2 / tV2 - tMass ) / tMass;
                    tF( 1 ) = ( u2 * u2 * A2 / tV2 + p2 * A2 - tMomentum ) / tMomentum;
                    tF( 2 ) = ( this->h( T2, p2 ) + 0.5 * u2 * u2 - tEnergy ) / tEnergyScale;

                    tError = norm( tF );

                    if( tError > 1e-6 && ( gesv( tJ, tF, tPivot, false ) != 0 || ++tCount >= 100 ) )
                    {
                        T2 = T1 ;
                        p2 = p1 ;
                        u2 = tU1 ;
                        return false;
                    }

                }

            }
            else // supersonic
            {
                BELFEM_ERROR( this->is_idgas(),
                             "a supersonic step needs an ideal gas model, the base pressure is not defined for this equation of state" );

                real tPb ;
                real tPhi ;
                if( ! this->base_pressure( T1, p1, tU1, tPb, tPhi ) )
                {
                    return false;
                }

                // J: impulse of the step balance per unit mass flow, base pressure on the step face
                const real tJs = tU1 + ( p1 * A1
                        + tPb * ( A2 - A1 ) ) / tMass ;

                // ideal gas: f( u2 ) = u2 + R T2 / u2 - J, df/du2 = ( 1 - 1/Ma2^2 ) / gamma2 > 0 for Ma2 > 1
                real tT ;
                real tMa ;
                real tGamma ;
                auto tBalance = [ & ]( const real u ) -> real
                {
                    tT = this->T_from_h( tEnergy - 0.5 * u * u, p1 );
                    tMa = u / this->c( tT, p1 );
                    tGamma = this->gamma( tT, p1 );
                    return ( u + this->R( tT, p1 ) * tT / u - tJs ) / tJs ;
                };

                // the supersonic branch ends at gTmin + 10 K, the floor base_pressure() also uses
                const real tTlow = gastables::gTmin + 10.0 ;
                const real tUhigh = std::sqrt( 2.0 * ( tEnergy - this->h( tTlow, p1 ) ) );

                // sonic point: Ma( u2 ) increases with u2 along the mass-energy curve
                real tUa = 0.0 ;
                real tUb = tUhigh ;
                for( uint k=0; k<100 && tUb - tUa > 1.0e-14 * tUb; ++k )
                {
                    const real tUm = 0.5 * ( tUa + tUb );
                    tBalance( tUm );
                    ( tMa < 1.0 ? tUa : tUb ) = tUm ;
                }
                tUa = tUb ;

                // an empty bracket: the sonic point lies at the floor
                if( ! ( tUa < tUhigh ) || tBalance( tUa ) > 0.0 || tBalance( tUhigh ) < 0.0 )
                {
                    u2 = tU1 ;
                    return false;
                }

                // supersonic root of the perfect gas with the inlet gamma and cp as the initial guess
                const real tGamma1 = this->gamma( T1, p1 );
                const real tDisc = tJs * tJs - 2.0 * ( tGamma1 * tGamma1 - 1.0 ) / ( tGamma1 * tGamma1 ) * tEnergyScale ;
                real tU = tDisc > 0.0 ?
                        tGamma1 / ( tGamma1 + 1.0 ) * ( tJs + std::sqrt( tDisc ) ) : 0.5 * ( tUa + tUhigh );

                tUb = tUhigh ;
                bool tConverged = false ;
                for( uint k=0; k<200; ++k )
                {
                    if( tU <= tUa || tU >= tUb )
                    {
                        tU = 0.5 * ( tUa + tUb );
                    }

                    const real tRes = tBalance( tU );

                    if( std::abs( tRes ) < 1.0e-14 || tUb - tUa < 1.0e-14 * tUb )
                    {
                        tConverged = true ;
                        break ;
                    }

                    ( tRes < 0.0 ? tUa : tUb ) = tU ;

                    tU -= tRes * tJs * tGamma / ( 1.0 - 1.0 / ( tMa * tMa ) );
                }

                if( ! tConverged )
                {
                    return false;
                }

                tBalance( tU );
                T2 = tT ;
                p2 = tMass * this->R( tT, p1 ) * tT / ( tU * A2 );
                u2 = tU ;

                if( ! ( tMa > 1.0 && ( this->s( T2, p2 ) - tEntropy ) / mR > -1.0e-12 ) )
                {
                    T2 = T1 ;
                    p2 = p1 ;
                    u2 = tU1 ;
                    return false;
                }
            }
        }

        return true;
    }

//------------------------------------------------------------------------------

    void
    Gas::compress(
            const real & A1,
            const real T1,
            const real p1,
            const real & u1,
            const real & A2,
                  real & T2,
                  real & p2,
                  real & u2 ) const
    {
        T2 = T1;
        p2 = p1;
        u2 = u1;

        if( std::abs( A1 - A2 ) < BELFEM_EPSILON )
        {
            return;
        }
        else
        {
            BELFEM_ERROR( A2 < A1,
                         "compress needs A2 <= A1, use expand for a widening duct ( A1=%12.3f, A2=%12.3f )",
                         A1,
                         A2 );

            real tMass = this->rho( T1, p1 ) * u1 * A1;

            real tEntropy = this->s( T1, p1 );

            real tEnergy = this->h( T1, p1 ) + 0.5 * u1 * u1;

            real tMa1 = u1 / this->c( T1, p1 );

            bool tSupersonic = tMa1 > 1.0 ;

            // a contraction accelerates a subsonic flow and decelerates a
            // supersonic one. it does not separate, so there is no Borda-Carnot
            // loss and the flow stays isentropic on either branch, only the
            // root of the area relation differs
            real tSonicArea = A1 / this->area_mach( tMa1, this->gamma( T1, p1 ) );

            BELFEM_ERROR( A2 >= tSonicArea,
                         "The duct is choked, A2=%12.6f m^2 is below the sonic area of %12.6f m^2",
                         A2,
                         tSonicArea );

            this->area_guess( T1, p1, tMa1, A1, A2, tSupersonic, T2, p2, u2 );

            this->isentropic_duct( tMass, tEntropy, tEnergy, A2, T2, p2, u2 );

            // the contraction must not switch branches
            BELFEM_ERROR( ( u2 / this->c( T2, p2 ) > 1.0 ) == tSupersonic,
                         "The flow changed regime inside the contraction for T1=%12.3f, p1=%12.3f, u1=%12.3f, A1=%12.3f, A2=%12.3f",
                         T1,
                         p1,
                         u1,
                         A1,
                         A2 );
        }
    }

//------------------------------------------------------------------------------

    namespace prandtlmeyer
    {
        /**
         * characteristic integral for the Prandtl-Meyer turn of a thermally
         * perfect ideal gas, the working object behind Gas::prandtl_meyer.
         *
         * the simple wave relation d(nu) = sqrt( Ma^2 - 1 ) * dV / V and the
         * adiabatic energy conservation dh + V dV = 0 combine to
         *
         *     nu( T ) = int_T^T1  cp * sqrt( Ma^2 - 1 ) / V^2  dT'
         *
         * along the isentrope through the upstream state, with
         * V^2 = 2 * ( ht - h ) and Ma^2 = V^2 / ( gamma * R * T ). the
         * integral carries the stagnation enthalpy of the upstream state, so
         * unlike the calorically perfect closed form, nu is not a state
         * function of the Mach number alone. one object serves one upstream
         * state.
         *
         * the caloric data of an ideal gas mixture is a piecewise cubic
         * spline on a uniform temperature grid. the quadrature panels align
         * with the spline knots, so a fixed Gauss rule per panel integrates
         * to round-off, and the panel integrals accumulated from T1 downward
         * are cached over the Newton iterations.
         */
        class Wave
        {
            //! gas that provides the caloric model, must be an ideal gas
            const Gas & mGas ;

            //! Gauss rule on [ -1, 1 ], owned by the gas object
            const Vector< real > & mX ;
            const Vector< real > & mW ;

            //! upstream temperature
            const real mT1 ;

            //! pressure handed to the caloric calls ( dummy for an ideal gas )
            const real mP1 ;

            //! specific gas constant
            const real mR ;

            //! stagnation enthalpy of the upstream state
            const real mHt ;

            //! knot spacing of the caloric spline
            const real mDeltaT ;

            //! largest spline knot at or below T1
            real mTknot ;

            //! stagnation temperature, root of h( T ) = ht
            real mT0 ;

            //! sonic temperature, root of 2 * ( ht - h ) = gamma * R * T
            real mTsonic ;

            //! cached integrals from knot mTknot - j * mDeltaT up to T1
            Cell< real > mNu ;

            //! number of valid entries in mNu
            index_t mNumCached = 0 ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            Wave(   const Gas & aGas,
                    const Vector< real > & aGaussPoints,
                    const Vector< real > & aGaussWeights,
                    const real T1,
                    const real p1,
                    const real u1 ) :
                mGas( aGas ),
                mX( aGaussPoints ),
                mW( aGaussWeights ),
                mT1( T1 ),
                mP1( p1 ),
                mR( aGas.R( T1, p1 ) ),
                mHt( aGas.h( T1, p1 ) + 0.5 * u1 * u1 ),
                mDeltaT( aGas.heat_spline().delta_x() )
            {
                BELFEM_ERROR( mGas.is_idgas(),
                        "prandtl_meyer needs an ideal gas model, the characteristic integral only closes if h is a function of T alone" );

                BELFEM_ERROR( T1 > gastables::gTmin,
                        "upstream temperature T1=%12.3f K undercuts the caloric table limit of %12.3f K",
                        T1,
                        gastables::gTmin );

                BELFEM_ERROR( u1 > mGas.c( T1, p1 ),
                        "upstream flow must be supersonic ( T1=%12.3f K, p1=%12.3f Pa, u1=%12.3f m/s )",
                        T1,
                        p1,
                        u1 );

                // largest spline knot at or below T1
                const real Tmin = mGas.heat_spline().x_min() ;
                mTknot = Tmin + std::floor( ( T1 - Tmin ) / mDeltaT ) * mDeltaT ;

                this->find_stagnation();
                this->find_sonic();

                // knot cache from T1 down to the table limit
                index_t tCapacity = ( index_t )
                        ( ( mTknot - gastables::gTmin ) / mDeltaT ) + 2 ;

                mNu.set_size( tCapacity, BELFEM_QUIET_NAN );

                // top piece from the anchor knot to T1
                mNu( 0 ) = this->panel( mTknot, mT1 );
                mNumCached = 1 ;
            }

//------------------------------------------------------------------------------

            ~Wave() = default ;

//------------------------------------------------------------------------------

            /**
             * integrand cp * sqrt( Ma^2 - 1 ) / V^2 , the negative slope
             * d(nu)/dT. vanishes at the sonic point, which makes the
             * quadrature benign there while the inverse map T( nu ) is
             * singular
             */
            real
            f( const real T ) const
            {
                const real cp = mGas.cp( T, mP1 );
                const real k  = cp / ( cp - mR );

                const real V2  = 2.0 * ( mHt - mGas.h( T, mP1 ) );
                const real Ma2 = V2 / ( k * mR * T );

                // Ma2 - 1 vanishes at the sonic point, clip round-off only
                return cp * std::sqrt( std::max( Ma2 - 1.0, 0.0 ) ) / V2 ;
            }

//------------------------------------------------------------------------------

            /**
             * turning angle in rad from the upstream state to temperature T
             * on the same isentrope, positive for T < T1
             */
            real
            nu( const real T )
            {
                // above the anchor knot: the compression side and the top
                // piece of the expansion side, both at most a few panels long
                if ( T >= mTknot )
                {
                    return T <= mT1 ?
                            this->integrate( T, mT1 ) :
                           -this->integrate( mT1, T );
                }

                // expansion below the anchor knot: smallest knot at or above T
                const index_t j = ( index_t )
                        std::floor( ( mTknot - T ) / mDeltaT );

                BELFEM_ASSERT( j + 1 < mNu.size(),
                        "T=%12.3f K undercuts the knot cache", T );

                // grow the cache knot by knot: the step from entry j - 1 to
                // entry j adds the interval [ Kj, Kj + dT ] just below the
                // already covered range
                while ( mNumCached <= j )
                {
                    const real Ka = mTknot - ( real ) mNumCached * mDeltaT ;

                    mNu( mNumCached ) = mNu( mNumCached - 1 )
                            + this->panel( Ka, Ka + mDeltaT );

                    ++mNumCached ;
                }

                return mNu( j )
                        + this->panel( T, mTknot - ( real ) j * mDeltaT );
            }

//------------------------------------------------------------------------------

            /**
             * temperature after turning by alpha, solved from
             * nu( T ) = alpha with a Newton iteration that a bisection
             * bracket safeguards against the sonic singularity of the
             * inverse map. Tguess enters as the initial iterate
             */
            real
            solve_T( const real alpha, const real Tguess )
            {
                if ( std::abs( alpha ) < 1e-14 )
                {
                    return mT1 ;
                }

                // bracket [ Ta, Tb ] with F( Ta ) > 0 and F( Tb ) < 0,
                // where F = nu - alpha decreases in T
                real Ta ;
                real Tb ;

                if ( alpha > 0.0 )
                {
                    // expansion towards lower temperature
                    Ta = gastables::gTmin ;
                    Tb = mT1 ;

                    BELFEM_ERROR( this->nu( Ta ) > alpha,
                            "expansion by alpha=%12.6f rad leaves the caloric table, T2 would undercut %12.3f K ( T1=%12.3f K )",
                            alpha,
                            gastables::gTmin,
                            mT1 );
                }
                else
                {
                    // smooth compression towards the sonic point
                    Ta = mT1 ;
                    Tb = mTsonic ;

                    BELFEM_ERROR( this->nu( Tb ) < alpha,
                            "compression by alpha=%12.6f rad reaches the sonic point, the isentropic limit is %12.6f rad ( T1=%12.3f K )",
                            alpha,
                            this->nu( Tb ),
                            mT1 );
                }

                real T = std::min( std::max( Tguess, Ta ), Tb );

                uint tCount = 0 ;

                while ( true )
                {
                    const real F = this->nu( T ) - alpha ;

                    if ( std::abs( F ) < 1e-12 )
                    {
                        break ;
                    }

                    // maintain the bracket
                    if ( F > 0.0 )
                    {
                        Ta = T ;
                    }
                    else
                    {
                        Tb = T ;
                    }

                    if ( Tb - Ta < 1e-12 * mT1 )
                    {
                        break ;
                    }

                    // Newton step, dF/dT = -f. near the sonic point f
                    // vanishes and the step degenerates, then the bisection
                    // takes over
                    const real df = this->f( T );

                    real Tn = df > BELFEM_EPSILON ?
                            T + F / df : 0.5 * ( Ta + Tb );

                    if ( ! ( Tn > Ta && Tn < Tb ) )
                    {
                        Tn = 0.5 * ( Ta + Tb );
                    }

                    T = Tn ;

                    BELFEM_ERROR( tCount++ < 200,
                            "no convergence for alpha=%12.6f rad ( T1=%12.3f K )",
                            alpha,
                            mT1 );
                }

                // the compression branch models smooth isentropic
                // compression only and must stay clear of the sonic point
                if ( alpha < 0.0 )
                {
                    const real cp = mGas.cp( T, mP1 );
                    const real k  = cp / ( cp - mR );
                    const real Ma2 = 2.0 * ( mHt - mGas.h( T, mP1 ) )
                            / ( k * mR * T );

                    BELFEM_ERROR( Ma2 > ( 1.0 + 1e-6 ),
                            "compression by alpha=%12.6f rad ends at Ma=%12.8f, too close to the sonic point ( T1=%12.3f K )",
                            alpha,
                            std::sqrt( std::max( Ma2, 0.0 ) ),
                            mT1 );
                }

                return T ;
            }

//------------------------------------------------------------------------------

            real
            T_sonic() const
            {
                return mTsonic ;
            }

//------------------------------------------------------------------------------

            real
            ht() const
            {
                return mHt ;
            }

//------------------------------------------------------------------------------
        private:
//------------------------------------------------------------------------------

            /**
             * Gauss integral of f over one panel, Ta and Tb must lie in
             * the same spline interval
             */
            real
            panel( const real Ta, const real Tb ) const
            {
                const real c0 = 0.5 * ( Tb + Ta );
                const real c1 = 0.5 * ( Tb - Ta );

                const uint n = mW.length() ;

                real tSum = 0.0 ;
                for ( uint k = 0; k < n; ++k )
                {
                    tSum += mW( k ) * this->f( c0 + c1 * mX( k ) );
                }

                return c1 * tSum ;
            }

//------------------------------------------------------------------------------

            /**
             * knot aligned integral of f over [ Ta, Tb ], Ta <= Tb
             */
            real
            integrate( const real Ta, const real Tb ) const
            {
                BELFEM_ASSERT( Ta <= Tb, "integrate needs Ta <= Tb" );

                // first knot strictly above Ta on the grid anchored at mTknot
                real tLo = Ta ;
                real tHi = mTknot
                        + ( std::floor( ( Ta - mTknot ) / mDeltaT ) + 1.0 )
                        * mDeltaT ;

                real tSum = 0.0 ;
                while ( tHi < Tb )
                {
                    tSum += this->panel( tLo, tHi );
                    tLo   = tHi ;
                    tHi  += mDeltaT ;
                }

                tSum += this->panel( tLo, Tb );

                return tSum ;
            }

//------------------------------------------------------------------------------

            /**
             * stagnation temperature from h( T0 ) = ht
             */
            void
            find_stagnation()
            {
                // h grows monotonically in T, Newton from below
                real T = mT1 ;

                uint tCount = 0 ;

                while ( true )
                {
                    const real dT = ( mHt - mGas.h( T, mP1 ) )
                            / mGas.cp( T, mP1 );

                    T += dT ;

                    // the sonic solve needs caloric data up to T0, and the
                    // spline extrapolates silently past its table limit
                    BELFEM_ERROR( T < gastables::gTmax,
                            "stagnation temperature exceeds the caloric table limit of %12.3f K ( T1=%12.3f K )",
                            gastables::gTmax,
                            mT1 );

                    if ( std::abs( dT ) < 1e-10 * T )
                    {
                        break ;
                    }

                    BELFEM_ERROR( tCount++ < 100,
                            "no convergence for the stagnation temperature ( T1=%12.3f K )",
                            mT1 );
                }

                mT0 = T ;
            }

//------------------------------------------------------------------------------

            /**
             * sonic temperature from 2 * ( ht - h ) = gamma * R * T,
             * bracketed by [ T1, T0 ]
             */
            void
            find_sonic()
            {
                // g = V^2 - a^2 falls monotonically from g( T1 ) > 0 in
                // the supersonic state to g( T0 ) = -a^2 < 0 at stagnation
                real Ta = mT1 ;
                real Tb = mT0 ;

                real T = 0.5 * ( Ta + Tb );

                uint tCount = 0 ;

                while ( true )
                {
                    const real cp = mGas.cp( T, mP1 );
                    const real k  = cp / ( cp - mR );
                    const real a2 = k * mR * T ;

                    const real g = 2.0 * ( mHt - mGas.h( T, mP1 ) ) - a2 ;

                    if ( std::abs( g ) < 1e-12 * a2 || Tb - Ta < 1e-12 * mT1 )
                    {
                        break ;
                    }

                    if ( g > 0.0 )
                    {
                        Ta = T ;
                    }
                    else
                    {
                        Tb = T ;
                    }

                    const real dkdT = -mR * mGas.dcpdT( T, mP1 )
                            / std::pow( cp - mR, 2 );

                    const real dg = -2.0 * cp - mR * ( k + T * dkdT );

                    real Tn = T - g / dg ;

                    if ( ! ( Tn > Ta && Tn < Tb ) )
                    {
                        Tn = 0.5 * ( Ta + Tb );
                    }

                    T = Tn ;

                    BELFEM_ERROR( tCount++ < 100,
                            "no convergence for the sonic temperature ( T1=%12.3f K )",
                            mT1 );
                }

                mTsonic = T ;
            }

//------------------------------------------------------------------------------
        };
    } /* namespace prandtlmeyer */

//------------------------------------------------------------------------------

    real
    Gas::prandtl_meyer_angle( const real T, const real p, const real & u ) const
    {

        real k = this->gamma( T, p );
        real Ma = u / this->c( T, p );

        return std::sqrt( ( k + 1. ) / ( k - 1. ) )
               * std::atan( std::sqrt( (  k - 1. ) / ( k + 1. ) *
               ( Ma * Ma - 1. ) ) )
               - std::atan( std::sqrt(  Ma * Ma - 1. ) );

    }

//------------------------------------------------------------------------------

    real
    Gas::prandtl_meyer(
                    const real T1,
                    const real p1,
                    const real & u1,
                    const real & alpha,
                          real & T2,
                          real & p2,
                          real & u2 ) const
    {
        this->init_gauss_rule();

        // characteristic integral along the isentrope of the upstream state,
        // errors out unless the gas model is ideal and the upstream flow is
        // supersonic
        prandtlmeyer::Wave tWave( *this, mGaussPoints, mGaussWeights,
                                  T1, p1, u1 );

        // initial guess from the calorically perfect closed form. on the
        // compression branch the perfect gas Newton would run into the
        // sonic singularity, the midpoint of the bracket serves instead
        real Tguess ;

        if( alpha < 0.0 )
        {
            Tguess = 0.5 * ( T1 + tWave.T_sonic() );
        }
        else
        {
            real k = this->gamma( T1, p1 );
            real Ma = u1 / this->c( T1, p1 );

            const real Ma1 = Ma;

            const real aNu2 = alpha + this->prandtl_meyer_angle( T1, p1, u1 );

            const real G = std::sqrt(( k + 1. ) / ( k - 1. ));

            real L;
            real f = 1.0;
            real df;

            uint tCount = 0;

            // best effort: the exact solver below only needs a starting
            // point, so bail out if the Newton overshoots past the sonic
            // singularity ( possible for a barely supersonic upstream )
            while( std::abs(f) > 0.001 && tCount++ < 50 )
            {
                L = std::sqrt( Ma * Ma - 1 );
                f = G * std::atan( L / G ) - std::atan( L ) - aNu2;
                df = ( G * G / ( L * L + G * G ) - 1. / ( 1. + L * L ))* Ma / L;

                Ma -= f/df;

                if( ! ( Ma > 1.0 + 1e-6 ) )   // also catches NaN
                {
                    Ma = Ma1;
                    break;
                }
            }

            // perfect gas temperature at the estimated Mach number
            const real Tt = T1 * ( 1.0 + 0.5 * ( k - 1. ) * Ma1 * Ma1 );

            Tguess = Tt / ( 1.0 + 0.5 * ( k - 1. ) * Ma * Ma );
        }

        T2 = tWave.solve_T( alpha, Tguess );

        // pressure decouples and follows from ds = 0
        p2 = p1 * std::exp( ( this->s( T2, p1 ) - this->s( T1, p1 ) )
                / this->R( T1, p1 ) );

        // velocity from energy conservation
        u2 = std::sqrt( 2.0 * ( tWave.ht() - this->h( T2, p1 ) ) );

        return u2 / this->c( T2, p2 );
    }

//------------------------------------------------------------------------------

    void
    Gas::init_gauss_rule() const
    {
        // fourteen points: exact for the quadratic cp of one spline interval with
        // round-off margin, and accurate to round-off on the 0.5-wide panels of
        // the erf profile in korst_dividing_velocity
        if( mGaussWeights.length() == 0 )
        {
            int_t n = 14 ;
            mGaussPoints.set_size( n );
            mGaussWeights.set_size( n );

            intpoints_gauss( &n, mGaussWeights.data(), mGaussPoints.data() );
        }
    }

//------------------------------------------------------------------------------

    real
    Gas::korst_dividing_velocity( const real aC2 ) const
    {
        this->init_gauss_rule();

        // the erf profile is 1 and 0 to round-off beyond |eta| = 6
        const real tL = 6.0 ;
        const real tPanel = 0.5 ;

        auto tPhi = []( const real aEta ) { return 0.5 * ( 1.0 + std::erf( aEta ) ); };

        // composite Gauss rule on [ a, b ]
        auto tIntegrate = [ & ]( const auto & aF, const real a, const real b )
        {
            const uint tN = std::max( 1u, ( uint ) std::ceil( ( b - a ) / tPanel ) );
            const real tH = ( b - a ) / tN ;
            real tSum = 0.0 ;
            for( uint i=0; i<tN; ++i )
            {
                const real tMid = a + ( i + 0.5 ) * tH ;
                for( uint k=0; k<mGaussPoints.length(); ++k )
                {
                    tSum += mGaussWeights( k ) * aF( tMid + 0.5 * tH * mGaussPoints( k ) );
                }
            }
            return 0.5 * tH * tSum ;
        };

        // Korst, Eq. K8 with Lambda = 1
        auto tLeft  = [ & ]( const real aEta ) { const real f = tPhi( aEta ); return f / ( 1.0 - aC2 * f * f ); };
        auto tRight = [ & ]( const real aEta ) { const real f = tPhi( aEta ); return f * ( 1.0 - f ) / ( 1.0 - aC2 * f * f ); };

        const real tTarget = tIntegrate( tRight, -tL, tL );

        real tEta = 0.2 ;
        uint tCount = 0 ;

        while( true )
        {
            const real tF = tIntegrate( tLeft, -tL, tEta ) - tTarget ;

            if( std::abs( tF ) < 1.0e-14 )
            {
                break ;
            }

            tEta -= tF / tLeft( tEta );

            BELFEM_ERROR( tCount++ < 100 && std::abs( tEta ) < tL,
                         "no dividing streamline found for C^2=%12.6f", aC2 );
        }

        return tPhi( tEta );
    }

//------------------------------------------------------------------------------

    bool
    Gas::recompression_pressure(
            const real T,
            const real p,
            const real & u,
            const real theta,
                  real & p3 ) const
    {
        p3 = p ;

        if( ! ( theta > 0.0 ) )
        {
            return true ;
        }

        const real tMa = u / this->c( T, p );

        if( ! ( tMa > 1.0 ) )
        {
            return false ;
        }

        // flow deflection behind a wave at angle beta, from the normal shock of the
        // normal velocity component; the tangential component is conserved
        auto tDeflection = [ & ]( const real aBeta, real & aP2 )
        {
            real tT2 ;
            real tUn2 ;
            this->shock( T, p, u * std::sin( aBeta ), tT2, aP2, tUn2 );
            return aBeta - std::atan2( tUn2, u * std::cos( aBeta ) );
        };

        // the weak root is the first beta above the Mach angle that reaches theta;
        // the deflection has a single maximum, past which the shock detaches
        const real tMu = std::asin( 1.0 / tMa );
        const uint tSteps = 400 ;
        const real tStep = ( 0.5 * constant::pi - tMu ) / tSteps ;

        real tBetaA = tMu ;
        real tDeltaA = 0.0 ;
        real tBetaB = tMu ;
        bool tFound = false ;

        for( uint k=1; k<=tSteps; ++k )
        {
            tBetaB = tMu + k * tStep ;
            const real tDeltaB = tDeflection( tBetaB, p3 );

            if( tDeltaB >= theta )
            {
                tFound = true ;
                break ;
            }
            if( tDeltaB < tDeltaA )
            {
                // the maximum lies between the last three samples: golden search
                // for it, and the weak root, if any, lies below it
                real tLo = tBetaA - tStep ;
                real tHi = tBetaB ;
                const real tG = 0.5 * ( std::sqrt( 5.0 ) - 1.0 );
                real tP ;
                for( uint i=0; i<100; ++i )
                {
                    const real tX1 = tHi - tG * ( tHi - tLo );
                    const real tX2 = tLo + tG * ( tHi - tLo );
                    if( tDeflection( tX1, tP ) > tDeflection( tX2, tP ) )
                    {
                        tHi = tX2 ;
                    }
                    else
                    {
                        tLo = tX1 ;
                    }
                }
                tBetaB = 0.5 * ( tLo + tHi );
                if( tDeflection( tBetaB, p3 ) < theta )
                {
                    return false ;
                }
                tFound = true ;
                break ;
            }

            tBetaA = tBetaB ;
            tDeltaA = tDeltaB ;
        }

        if( ! tFound )
        {
            return false ;
        }

        for( uint k=0; k<100; ++k )
        {
            const real tBeta = 0.5 * ( tBetaA + tBetaB );

            if( tDeflection( tBeta, p3 ) < theta )
            {
                tBetaA = tBeta ;
            }
            else
            {
                tBetaB = tBeta ;
            }
        }

        tDeflection( 0.5 * ( tBetaA + tBetaB ), p3 );

        return true ;
    }

//------------------------------------------------------------------------------

    real
    Gas::base_pressure( const real T, const real p, const real & u ) const
    {
        real tPhi ;
        return this->base_pressure( T, p, u, tPhi );
    }

//------------------------------------------------------------------------------

    real
    Gas::base_pressure( const real T, const real p, const real & u, real & aPhi ) const
    {
        // u may alias aPhi
        const real tU = u ;

        real tPb ;

        switch( this->base_pressure_exit( T, p, tU, tPb, aPhi ) )
        {
            case( BasePressureExit::Found ) :
            {
                break ;
            }
            case( BasePressureExit::Floor ) :
            {
                BELFEM_ERROR( false, "upstream temperature T=%12.3f K is too close to the caloric table limit", T );
                break ;
            }
            case( BasePressureExit::StagnationOffTable ) :
            {
                BELFEM_ERROR( false, "stagnation temperature exceeds the caloric table limit of %12.3f K ( T=%12.3f K, u=%12.3f m/s )",
                             gastables::gTmax, T, tU );
                break ;
            }
            case( BasePressureExit::DetachedBeforeRoot ) :
            {
                BELFEM_ERROR( false, "the recompression of the base flow detaches before the base pressure is reached for T=%12.3f K, p=%12.3f Pa, u=%12.3f m/s", T, p, tU );
                break ;
            }
            case( BasePressureExit::NoSignChange ) :
            {
                BELFEM_ERROR( false, "no base pressure found for T=%12.3f K, p=%12.3f Pa, u=%12.3f m/s", T, p, tU );
                break ;
            }
            case( BasePressureExit::DetachedInBracket ) :
            {
                BELFEM_ERROR( false, "the recompression of the base flow detaches inside the bracket for T=%12.3f K, p=%12.3f Pa, u=%12.3f m/s", T, p, tU );
                break ;
            }
            case( BasePressureExit::DetachedAtRoot ) :
            {
                BELFEM_ERROR( false, "the recompression of the base flow detaches at the base pressure for T=%12.3f K, p=%12.3f Pa, u=%12.3f m/s", T, p, tU );
                break ;
            }
        }

        return tPb ;
    }

//------------------------------------------------------------------------------

    bool
    Gas::base_pressure( const real T, const real p, const real & u, real & aPb, real & aPhi ) const
    {
        return this->base_pressure_exit( T, p, u, aPb, aPhi ) == BasePressureExit::Found ;
    }

//------------------------------------------------------------------------------

    Gas::BasePressureExit
    Gas::base_pressure_exit( const real T, const real p, const real & u, real & aPb, real & aPhi ) const
    {
        // u may alias an output
        const real tU = u ;

        aPb  = p ;
        aPhi = BELFEM_QUIET_NAN ;

        BELFEM_ERROR( this->is_idgas(),
                     "the base pressure needs an ideal gas model, the characteristic integral only closes if h is a function of T alone" );

        BELFEM_ERROR( tU > this->c( T, p ),
                     "upstream flow must be supersonic ( T=%12.3f K, p=%12.3f Pa, u=%12.3f m/s )", T, p, tU );

        // the walk down the isentrope ends 10 K above the table floor
        const real tTlow = gastables::gTmin + 10.0 ;

        if( ! ( T > tTlow ) )
        {
            return BasePressureExit::Floor ;
        }

        const real tHt = this->h( T, p ) + 0.5 * tU * tU ;

        // the Newton iteration for the stagnation temperature starts at T and
        // overshoots on its first step, which must stay on the table as well
        if( ! ( tHt < this->h( gastables::gTmax, p ) )
            || ! ( T + 0.5 * tU * tU / this->cp( T, p ) < gastables::gTmax ) )
        {
            return BasePressureExit::StagnationOffTable ;
        }

        this->init_gauss_rule();

        prandtlmeyer::Wave tWave( *this, mGaussPoints, mGaussWeights, T, p, tU );

        const real tS  = this->s( T, p );
        const real tR  = this->R( T, p );

        // Korst's matching condition ( assumption 6 ) at the base temperature Tb of
        // the expanded stream: total pressure of the dividing streamline minus the
        // pressure behind the recompression that turns back by the expansion angle
        auto tResidual = [ & ]( const real Tb, real & aRes, real & aPbT, real & aPhiB )
        {
            aPbT = p * std::exp( ( this->s( Tb, p ) - tS ) / tR );

            const real tUb = std::sqrt( 2.0 * ( tHt - this->h( Tb, aPbT ) ) );
            const real tTheta = tWave.nu( Tb );

            // Crocco number squared of the expanded stream
            const real tX = 0.5 * ( this->gamma( Tb, aPbT ) - 1.0 ) * std::pow( tUb / this->c( Tb, aPbT ), 2 );

            aPhiB = this->korst_dividing_velocity( tX / ( 1.0 + tX ) );

            const real tUd = aPhiB * tUb ;
            const real tTd = this->T_from_h( tHt - 0.5 * tUd * tUd, aPbT );

            real tTtd ;
            real tPtd ;
            this->total( tTd, aPbT, tUd, tTtd, tPtd );

            real tP3 ;
            if( ! this->recompression_pressure( Tb, aPbT, tUb, tTheta, tP3 ) )
            {
                return false ;
            }

            aRes = ( tPtd - tP3 ) / p ;
            return true ;
        };

        // the residual is positive at Tb = T, where nothing turns; walk down the
        // isentrope towards the floor until it changes sign
        const uint tSteps = 200 ;
        const real tStep = ( T - tTlow ) / tSteps ;

        real tTa = T ;
        real tTb = T ;
        real tRes ;
        real tPb ;
        real tPhi ;
        bool tFound = false ;

        for( uint k=1; k<=tSteps; ++k )
        {
            tTb = T - k * tStep ;

            if( ! tResidual( tTb, tRes, tPb, tPhi ) )
            {
                // bisect for the attachment boundary between tTa and tTb; the root
                // can only lie on its attached side
                real tAtt = tTa ;
                real tDet = tTb ;
                for( uint i=0; i<60; ++i )
                {
                    const real tTm = 0.5 * ( tAtt + tDet );
                    real tResM ;
                    real tPbM ;
                    real tPhiM ;
                    ( tResidual( tTm, tResM, tPbM, tPhiM ) ? tAtt : tDet ) = tTm ;
                }
                if( ! ( tResidual( tAtt, tRes, tPb, tPhi ) && tRes < 0.0 ) )
                {
                    return BasePressureExit::DetachedBeforeRoot ;
                }
                tTb = tAtt ;
                tFound = true ;
                break ;
            }

            if( tRes < 0.0 )
            {
                tFound = true ;
                break ;
            }

            tTa = tTb ;
        }

        if( ! tFound )
        {
            return BasePressureExit::NoSignChange ;
        }

        for( uint k=0; k<100; ++k )
        {
            const real tTm = 0.5 * ( tTa + tTb );

            if( ! tResidual( tTm, tRes, tPb, tPhi ) )
            {
                return BasePressureExit::DetachedInBracket ;
            }

            if( tRes > 0.0 )
            {
                tTa = tTm ;
            }
            else
            {
                tTb = tTm ;
            }
        }

        if( ! tResidual( 0.5 * ( tTa + tTb ), tRes, tPb, tPhi ) )
        {
            return BasePressureExit::DetachedAtRoot ;
        }

        aPb  = tPb ;
        aPhi = tPhi ;

        return BasePressureExit::Found ;
    }

//------------------------------------------------------------------------------


    void
    Gas::shock(  const real T1, const real p1, const real & u1,
                       real & T2,       real & p2,       real & u2 ) const
    {
        real tOmega0 = 0.9;
        real tOmega1 ;
        real tOmega ;

        real tMa1 = u1 / this->c( T1, p1 );

        if ( tMa1 < 1.001 )
        {
            T2 = T1;
            p2 = p1;
            u2 = u1;
        }
        else
        {
            real tHt = this->h( T1, p1 ) + 0.5 * u1 * u1;

            // datum-free scale of the energy residual
            const real tEnergyScale = this->cp( T1, p1 ) * T1 + 0.5 * u1 * u1;

            real tGamma = this->gamma( T1, p1 );

            // state vector: rho2, u2, T2
            Vector< real > & tX = mShockX ;
            real & tRho2 = tX( 0 );
            real & tU2 = tX( 1 );
            real & tT2 = tX( 2 );

            real tTt = T1 * ( 1.0 + 0.5 * ( tGamma - 1.0 ) * tMa1 * tMa1 );

            real tMa2 = std::sqrt(
                    ( tTt / T1 ) / ( tGamma * tMa1 * tMa1 - 0.5 * ( tGamma - 1.0 )));

            tT2 = tTt / ( 1.0 + 0.5 * ( tGamma - 1.0 ) * tMa2 * tMa2 );

            if( tT2 > gastables::gTmax - 1000.0 )
            {
                tT2 = gastables::gTmax - 1000.0 ;
            }

            p2 = p1 * std::pow( tT2 / T1, tGamma / ( tGamma - 1.0 ));

            tRho2 = this->rho( tT2, p2 );

            tU2 = tMa2 * std::sqrt( this->R( tT2, p2 ) * tGamma * tT2 );

            real tM = this->rho( T1, p1 ) * u1;

            real tI = p1 + tM * u1;

            Matrix< real > & tJ = mShockJacobian ;

            Vector< real > & tY = mShockY ;

            real tResiduum = BELFEM_REAL_MAX;

            uint tCount = 0;

            Vector< int_t > & tPivot = mShockPivot ;

            real tTmax = gastables::gTmax - 1.0 ;

            while ( tResiduum > 1.0e-9 )
            {
                tJ( 0, 0 ) = tU2;
                tJ( 1, 0 ) = ( this->R( tT2, p2 ) * tT2 + tU2 * tU2 );

                tJ( 2, 0 ) = 0.0;

                tJ( 0, 1 ) = tRho2;
                tJ( 1, 1 ) = 2.0 * tRho2 * tU2;
                tJ( 2, 1 ) = tU2;

                tJ( 0, 2 ) = 0.0;

                tJ( 1, 2 ) = this->R( tT2, p2 ) * tRho2;
                tJ( 2, 2 ) = this->cp( tT2, p2 );

                p2 = this->p( tT2, 1.0 / tRho2 );

                tY( 0 ) = ( tRho2 * tU2 - tM );
                tY( 1 ) = ( p2 + tRho2 * tU2 * tU2 - tI );
                tY( 2 ) = ( this->h( tT2, p2 ) + 0.5 * tU2 * tU2 - tHt );

                tResiduum = std::sqrt(
                        std::pow( tY( 0 ) / tM, 2 )
                        + std::pow( tY( 1 ) / tI, 2 )
                        + std::pow( tY( 2 ) / tEnergyScale, 2 ));

                gesv( tJ, tY, tPivot );

                tOmega1 = std::abs( 0.9 * ( tX( 2 ) - tTmax ) / tY( 2 ) );
                tOmega = tOmega1 < tOmega0 ? tOmega1 : tOmega0 ;

                if ( tOmega < 1e-6 )
                {
                    this->total( T1, p1, u1, T2, p2 ) ;

                    p2 = this->p( tX( 2 ), 1.0 / tX( 0 ));

                    u2 = tX( 1 );

                    return ;
                }
                tX -= tOmega * tY;

                BELFEM_ERROR( tCount++ < 1000,
                             "Infinite loop in Gas::shock" );
            }

            T2 = tX( 2 );
            p2 = this->p( tX( 2 ), 1.0 / tX( 0 ));
            u2 = tX( 1 );
        }
 }

//------------------------------------------------------------------------------

    void
    Gas::shock( const real T1, const real p1, const real & u1, const real & alpha,
           real & T2, real & p2, real & u2, real & beta ) const
    {
        // - - - - - - - - - - - - - - - - - - - - - - - - -
        // Step 1: indentify min and max possible beta-angle
        // - - - - - - - - - - - - - - - - - - - - - - - - -

        real tMa1 = u1 / this->c( T1, p1 );

        BELFEM_ERROR( tMa1 > 0.0,
            "Mach number must be > 0 ( is %f )",
                     ( float ) tMa1 );

        real tBetaA = std::asin( 1.0 / tMa1 );

        // - - - - - - - - - - - - - - - - - - - - - - - - -
        // Step 1: indentify min and max possible beta-angle
        // - - - - - - - - - - - - - - - - - - - - - - - - -

        // critical angle ( correlation for air )
        real tBetaB = ( ( ( -0.1189 / tMa1 + 1.1617 ) / tMa1 - 0.7708 ) / ( tMa1 * tMa1 ) + 1.1832 ) ;

        real tDeltaB = ( tBetaB - tBetaA ) / 20.0;

        real tFA = this->shock_beta( T1, p1, u1, alpha, T2, p2, u2, tBetaA );
        real tFB = tFA;

        tBetaB = tBetaA;

        uint tCountB = 0;

        while( tFB > 0.0 )
        {
            tFA = tFB;

            tBetaA = tBetaB;

            tBetaB += tDeltaB;

            tFB = this->shock_beta_simple( T1, p1, u1, alpha, T2, p2, u2, tBetaB );

            BELFEM_ERROR( tCountB++ < 100,
                    "No sign change found while bracketing the shock angle" );
        }

        // one more step for safety
        tBetaB += tDeltaB;

        // - - - - - - - - - - - - - - - - - - - - - - - - -
        // Step 2: initial iteration using bisection
        // - - - - - - - - - - - - - - - - - - - - - - - - -

        uint tCount = 0;
        beta  = tBetaB;

        real tF =  this->shock_beta( T1, p1, u1, alpha, T2, p2, u2, beta );

        while ( std::abs( tF ) > 1.0e-3 )
        {

            beta = 0.5 * ( tBetaA + tBetaB );

            tF = this->shock_beta( T1, p1, u1, alpha, T2, p2, u2, beta );

            if( tFA * tF > 0 )
            {
                tBetaA = beta;
                tFA = tF;
            }
            else
            {
                tBetaB = beta;
            }

            BELFEM_ERROR( tCount++ < 1000, "too many iterations" );
        }

    }

//------------------------------------------------------------------------------
    real
    Gas::v( const uint aIndex, const real T, const real p ) const
    {
        return mEoS->v( aIndex, T, p );
    }
//------------------------------------------------------------------------------

    real
    Gas::h( const uint aIndex, const real T, const real p ) const
    {
        // read-only handle: the component is only evaluated here
        const gastables::RefGas * tComponent = mComponents( aIndex );

        // RefGas::h returns J/kg
        return tComponent->h( T ) + mEoS->hdep( aIndex, T, p );
    }

//------------------------------------------------------------------------------

    real
    Gas::cp( const uint aIndex, const real T, const real p ) const
    {
        // read-only handle: the component is only evaluated here
        const gastables::RefGas * tComponent = mComponents( aIndex );

        return tComponent->heat_spline()->deval( T )
            / tComponent->data()->M()
            + mEoS->cpdep( aIndex, T, p );
    }

    real
    Gas::dcpdT( const uint aIndex, const real T, const real p ) const
    {
        // read-only handle: the component is only evaluated here
        const gastables::RefGas * tComponent = mComponents( aIndex );

        // ideal gas contribution
        real tdCpdT0 = tComponent->heat_spline()->ddeval( T )
                    /  tComponent->data()->M() ;

        // departure Hi
        real tT1 = std::min( 1.001 * T, gastables::gTmax );
        real tdCpdepdT1 = mEoS->cpdep( aIndex, tT1, p ) ;

        // departure Low
        real tT0 = std::max( 0.999 * T, gastables::gTmin );
        real tdCpdepdT0 = mEoS->cpdep( aIndex, tT0, p ) ;

        return tdCpdT0 + ( tdCpdepdT1 - tdCpdepdT0 ) / ( tT1 - tT0 );
    }

//------------------------------------------------------------------------------

    void
    Gas::print() const
    {
        std::fprintf( stdout, "             Molar    Mass\n" );
        for( uint k=0; k<mNumberOfComponents; ++k )
        {
            std::fprintf( stdout, "%3d %8s %6.4e %6.4e \n",
                    k,
                    mComponents( k )->label().c_str(),
                    mMolarFractions( k ),
                    mMassFractions( k ) );
        }
    }

//------------------------------------------------------------------------------

    void
    Gas::link_to_idgas_property_functions()
    {
        mFunctionCp = &Gas::idgas_cp;
        mFunctiondCpdT = &Gas::idgas_dcpdT;
        mFunctionCv = &Gas::idgas_cv;
        mFunctionGamma = &Gas::idgas_gamma;
        mFunctionC = &Gas::idgas_c;
        mFunctionH = &Gas::idgas_h;
        mFunctionS = &Gas::idgas_s;
        mFunctionDHDP = &Gas::dhdp_idgas ;
        mFunctionDSDT = &Gas::idgas_dsdT;
        mFunctionDSDP = &Gas::idgas_dsdp;
        mFunctionMU = &Gas::idgas_mu;
        mFunctionLAMBDA = &Gas::idgas_lambda;
    }

//------------------------------------------------------------------------------

    void
    Gas::link_to_realgas_property_functions()
    {
        mFunctionCp = &Gas::realgas_cp;
        mFunctiondCpdT = &Gas::realgas_dcpdT;
        mFunctionH = &Gas::realgas_h;
        mFunctionCv = &Gas::realgas_cv;
        mFunctionGamma = &Gas::realgas_gamma;
        mFunctionC = &Gas::realgas_c;
        mFunctionS = &Gas::realgas_s;
        mFunctionDHDP = &Gas::dhdp_eos_departure ;
        mFunctionDSDT = &Gas::realgas_dsdT;
        mFunctionDSDP = &Gas::realgas_dsdp;
        mFunctionMU = &Gas::realgas_mu;
        mFunctionLAMBDA = &Gas::realgas_lambda;
    }

//------------------------------------------------------------------------------

    void
    Gas::link_to_helmholtz_property_functions()
    {
        mFunctionCp = &Gas::helmholtz_cp;
        mFunctiondCpdT = &Gas::helmholtz_dcpdT;
        mFunctionH = &Gas::helmholtz_h;
        mFunctionCv = &Gas::helmholtz_cv;
        mFunctionGamma = &Gas::helmholtz_gamma;
        mFunctionC = &Gas::helmholtz_c;
        mFunctionS = &Gas::helmholtz_s;
        mFunctionDHDP = &Gas::dhdp_differential_quotient ;
        mFunctionDSDT = &Gas::helmholtz_dsdT;
        mFunctionDSDP = &Gas::helmholtz_dsdp;
        mFunctionMU = &Gas::helmholtz_mu;
        mFunctionLAMBDA = &Gas::helmholtz_lambda;
    }

//------------------------------------------------------------------------------

    gastables::GasData *
    Gas::data( const index_t aIndex )
    {
        BELFEM_ASSERT( aIndex < mNumberOfComponents,
                      "Requested Index is out of bounds ( %lu vs %lu )",
                      ( long unsigned int ) aIndex,
                      ( long unsigned int ) mNumberOfComponents );

        return mComponents( aIndex )->data();
    }

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

    const gastables::GasData *
    Gas::data( const index_t aIndex ) const
    {
        BELFEM_ASSERT( aIndex < mNumberOfComponents,
                      "Requested Index is out of bounds ( %lu vs %lu )",
                      ( long unsigned int ) aIndex,
                      ( long unsigned int ) mNumberOfComponents );

        // read-only handle on the component, so the const overload of
        // RefGas::data() is the one that answers
        const gastables::RefGas * tComponent = mComponents( aIndex );

        return tComponent->data();
    }

//------------------------------------------------------------------------------

    void
    Gas::check_thermo_exists()
    {
        for ( uint k = 0; k < mNumberOfComponents; ++k )
        {
            BELFEM_ERROR( mComponents( k )->has_thermo(),
                         "No thermodynamic data for %s found in database.",
                         mComponents( k )->label().c_str());
        }
    }

//------------------------------------------------------------------------------

    // special subroutine needed for shock
    real
    Gas::shock_beta_simple( const real T1,
                const real p1,
                const real & u1,
                const real & alpha,
                real & T2,
                real & p2,
                real & u2,
                const real & beta ) const
    {
        real tV  = u1 * std::cos( beta );
        real tU1 = u1 * std::sin( beta );
        real tU2;
        real tK = 1.4;

        real tMa1 = u1 / std::sqrt( tK * this->R( T1, p1 ) * T1 );
        real tTt  = T1 * ( 1.0 + 0.5 * ( tK - 1.0 ) * tMa1 * tMa1 );

        real tMa2 = std::sqrt( tTt / ( T1 * ( tK * tMa1 * tMa1 - 0.5 * ( tK - 1.0 ) ) ) );

        T2 = tTt / ( 1.0 + 0.5 * ( tK - 1.0 ) * tMa2 * tMa2 );
        p2 = p1 * std::pow( ( T2 / T1 ), tK / ( tK - 1.0 ) );
        tU2 = tMa2 * std::sqrt( tK * this->R( T1, p1 ) * T2 );

        u2 = std::sqrt( tU2 * tU2 + tV * tV );

        return tU2 / tU1 - std::tan( beta - alpha ) / std::tan( beta );
    }

//------------------------------------------------------------------------------

    // special subroutine needed for shock
    real
    Gas::shock_beta( const real T1,
                     const real p1,
                     const real & u1,
                     const real & alpha,
                     real & T2,
                     real & p2,
                     real & u2,
                     const real & beta ) const
    {
        real tV  = u1 * std::cos( beta );
        real tU1 = u1 * std::sin( beta );
        real tU2;

        if( tU1 > this->c( T1, p1 ) )
        {
            this->shock( T1, p1, tU1, T2, p2, tU2 );
        }
        else
        {
            T2 = T1;
            p2 = p1;
            tU2 = tU1;
        }

        u2 = std::sqrt( tU2 * tU2 + tV * tV );

        return tU2 / tU1 - std::tan( beta - alpha ) / std::tan( beta );
    }

//------------------------------------------------------------------------------

    // enthalpy derivative to pressure ( needed for total temperature )
    real
    Gas::dhdp( const real T, const real p ) const
    {
        mStatevals.update_Tp( T, p );

        if ( !mStatevals.test( BELFEM_STATEVAL_DHDP ) )
        {
            mStatevals.set( BELFEM_STATEVAL_DHDP,
                            ( this->*mFunctionDHDP )( T, p ));
        }

        return mStatevals.get( BELFEM_STATEVAL_DHDP );
    }

//------------------------------------------------------------------------------

    void
    Gas::update_mixture_entropy()
    {
        mMixtureEntropy = 0.0 ;

        // condensed phases do not mix
        const Vector<real> & tFractions = this->transport_fractions();

        for( real tX : tFractions )
        {
            if ( tX > 1e-9 )
            {
                mMixtureEntropy -= tX * std::log(tX );
            }
        }
    }

//------------------------------------------------------------------------------

    real
    Gas::gas_fraction() const
    {
        if ( mCondensed.size() == 0 )
        {
            return 1.0;
        }

        // not 1 - condensed, which cancels when little gas is left
        real tGas = 0.0;

        for ( uint k = 0; k < mNumberOfComponents; ++k )
        {
            if ( ! mComponents( k )->is_condensed() )
            {
                tGas += mMolarFractions( k );
            }
        }

        // no gas: keep the all-gas value
        return tGas > 0.0 ? tGas : 1.0;
    }

//------------------------------------------------------------------------------

    const Vector<real> &
    Gas::transport_fractions() const
    {
        return mCondensed.size() == 0 ? mMolarFractions : mGasFractions;
    }

//------------------------------------------------------------------------------

}