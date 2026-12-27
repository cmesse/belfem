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
#include "cl_FEM_PhysicalBoundaryCondition.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_Node.hpp"
#include "cl_Logger.hpp"
#include "fn_sprint.hpp"

namespace belfem
{
    namespace fem
    {

        PhysicalBoundaryCondition::PhysicalBoundaryCondition( const index_t aIndex ) :
            mIndex( aIndex )
        {

        }
//-----------------------------------------------------------------------------

        PhysicalBoundaryCondition::~PhysicalBoundaryCondition()
        {
            delete mFunction ;
        }

//-----------------------------------------------------------------------------

        index_t
        PhysicalBoundaryCondition::index() const
        {
            return mIndex ;
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::set_function( SourceFunction * aBCFunction )
        {
            mFunction = aBCFunction ;
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::set_direction(real x, real y, real z)
        {
            mDirection(0) = x;
            mDirection(1) = y;
            mDirection(2) = z;
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::set_type( BoundaryConditionType aType)
        {
            mType = aType ;
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::set_units( unit aUnits)
        {
            mUnits = aUnits ;
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::set_amplitude_is_flux_density( const bool aFlag )
        {
            mAmplitudeIsFluxDensity = aFlag ;
        }

//-----------------------------------------------------------------------------

        bool
        PhysicalBoundaryCondition::amplitude_is_flux_density() const
        {
            return mAmplitudeIsFluxDensity ;
        }

        //-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::set_domains( Vector < id_t > aDomains, const bool aIsThinShell )
        {
            mIsThinShell = aIsThinShell ;
            mDomains = aDomains ;
        }

//-----------------------------------------------------------------------------

        SourceFunction *
        PhysicalBoundaryCondition::function()
        {
            return mFunction ;
        }

//-----------------------------------------------------------------------------

        Vector < id_t > &
        PhysicalBoundaryCondition::domains()
        {
            return mDomains ;
        }

//-----------------------------------------------------------------------------

        BoundaryConditionType
        PhysicalBoundaryCondition::type()
        {
            return mType ;
        }

//-----------------------------------------------------------------------------

        bool
        PhysicalBoundaryCondition::is_thinshell()
        {
            return mIsThinShell ;
        }

//-----------------------------------------------------------------------------

        real
        PhysicalBoundaryCondition::value()
        {
            return mValue ;
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::fix( real aValue )
        {
            mValue = aValue*mScale ;

            // circuit types receive their value through fix() from the
            // circuit loop ( rank 0 ); publish it to the mesh global here,
            // since impose_bc() skips these types
            this->update_global() ;
        }

//-----------------------------------------------------------------------------

        Vector < real > &
        PhysicalBoundaryCondition::direction()
        {
            return mDirection ;
        }

//-----------------------------------------------------------------------------

        unit
        PhysicalBoundaryCondition::units()
        {
            return mUnits ;
        }

//-----------------------------------------------------------------------------


        void
        PhysicalBoundaryCondition::set_field( DofManager * aField)
        {
            mDofMngr = aField ;
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::set_scale( real aScale )
        {
            mScale = aScale ;
        }

//-----------------------------------------------------------------------------

        real &
        PhysicalBoundaryCondition::scale()
        {
            return mScale ;
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::set_label( const string & aLabel )
        {
            mLabel = aLabel ;
        }

//-----------------------------------------------------------------------------

        const string &
        PhysicalBoundaryCondition::label() const
        {
            return mLabel ;
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::update_global()
        {
            if ( mLabel.size() > 0
                && mDofMngr != nullptr
                && mDofMngr->mesh()->global_variable_exists( mLabel ) )
            {
                mDofMngr->mesh()->global_variable_data( mLabel ) = mValue ;
            }
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::impose_bc( real aTime )
        {
            BELFEM_ERROR(mDofMngr!= nullptr,"The boundary condition does not have a Dof Manager") ;

            if (mType !=  BoundaryConditionType::Bearing
                && mType != BoundaryConditionType::CircuitCurrent
                && mType != BoundaryConditionType::CircuitVoltage) mValue = mFunction->compute(aTime) * mScale ;

            // publish the imposed value to this condition's mesh global.
            // MUST sit before the switch: every handled case returns early.
            // Circuit types are published from fix() instead ( their mValue
            // here is whatever the circuit loop last set on this rank )
            if ( mType != BoundaryConditionType::CircuitCurrent
                && mType != BoundaryConditionType::CircuitVoltage )
            {
                this->update_global() ;
            }

            switch (mType)
            {
                case ( BoundaryConditionType::Bearing ) :
                case ( BoundaryConditionType::Current ) :
                case ( BoundaryConditionType::Voltage ) :
                case ( BoundaryConditionType::CircuitCurrent ) :
                case ( BoundaryConditionType::CircuitVoltage ) :
                {
                    //cases already handled in the Maxwell Factory or in the script
                    return ;
                }
                case ( BoundaryConditionType::Gauge ) :
                {
                    // mValue carries the scale and is what the global publishes
                    for(id_t tID : mDomains)
                    {
                        mDofMngr->bearing( tID )->impose_dirichlet( mValue ) ;
                    }
                    return ;
                }
                case ( BoundaryConditionType::Dirichlet ) :
                {
                    for ( Dof * tDof : mDirichletDofs )
                    {
                        tDof->fix( mValue ) ;
                    }
                    return ;
                }
                case ( BoundaryConditionType::Background ) : //Maxwell Specific
                {
                    // this BC is imposed weakly with its own stiffness matrix
                    return ;
                }
                case ( BoundaryConditionType::BackgroundDirichlet ) : //Maxwell Specific
                {
                    // MaxwellBoundaryConditionFactory refuses this type. The value below omits
                    // mScale, which carries the nu0 = 1/mu0 conversion for a background stated
                    // in tesla. Omitting it would make the imposed field about 8e5 times too small.
                    for(id_t tID : mDomains)
                    {
                        for (mesh::Node * tNode : mDofMngr->sideset(tID)->nodes())
                        {
                            real tValue = -1.0*(mFunction->compute(aTime)*mDirection(0)*tNode->x()+
                                          mFunction->compute(aTime)*mDirection(1)*tNode->y()+
                                          mFunction->compute(aTime)*mDirection(2)*tNode->z());
                            if(!tNode->is_duplicate())
                            {
                                mDofMngr->dof(mDofMngr->calculate_dof_id(tNode,0))->fix(tValue) ;
                            }
                        }
                    }
                    return ;
                }
                default:
                {
                    BELFEM_ERROR(false, "Boundary condition imposition not implemented yet") ;
                }
            }
        }

//-----------------------------------------------------------------------------

        void
        PhysicalBoundaryCondition::link_dirichlet_dofs()
        {
            mDofMngr->fix_nodes_on_sidesets( mDomains, mDirichletDofs, mDirichletSideSets );
        }

//-----------------------------------------------------------------------------

        const Cell< Dof * > &
        PhysicalBoundaryCondition::dirichlet_dofs() const
        {
            return mDirichletDofs ;
        }

//-----------------------------------------------------------------------------

        const Cell< id_t > &
        PhysicalBoundaryCondition::dirichlet_sidesets() const
        {
            return mDirichletSideSets ;
        }

//-----------------------------------------------------------------------------

        bool
        PhysicalBoundaryCondition::is_constant( real & aValue ) const
        {
            if ( mType == BoundaryConditionType::Bearing )
            {
                aValue = 0.0 ;
                return true ;
            }
            if ( mFunction == nullptr || mFunction->type() != SourceFunctionType::Constant ) return false ;
            aValue = mFunction->compute( 0.0 ) * mScale ;
            return true ;
        }

//-----------------------------------------------------------------------------

        void
        link_dirichlet_conditions(
                const Cell< PhysicalBoundaryCondition * > & aConditions,
                DofManager                                * aField,
                const Cell< id_t >                        & aZeroSideSets )
        {
            for ( PhysicalBoundaryCondition * tCondition : aConditions )
            {
                if ( tCondition->type() == BoundaryConditionType::Dirichlet ) tCondition->link_dirichlet_dofs();
            }
            if ( comm_rank() != 0 ) return ;

            // a null condition stands for a plane that fixes the field to zero
            struct Prescription
            {
                PhysicalBoundaryCondition * mCondition = nullptr ;
                const char *                mKind      = "" ;
                id_t                        mID        = gNoID ;
            };

            auto tName = []( const Prescription & aPrescription ) -> string
            {
                string aName = sprint( "%s %lu", aPrescription.mKind, ( long unsigned int ) aPrescription.mID );
                if ( aPrescription.mCondition != nullptr && aPrescription.mCondition->label().size() > 0 )
                {
                    aName += " ( " + aPrescription.mCondition->label() + " )" ;
                }
                return aName ;
            };

            Map< id_t, Prescription > tPrescribed ;

            auto tAdd = [ & ]( Dof * aDof, const Prescription & aNew )
            {
                if ( ! tPrescribed.key_exists( aDof->id() ) )
                {
                    tPrescribed[ aDof->id() ] = aNew ;
                    return ;
                }
                const Prescription & tOld = tPrescribed( aDof->id() );
                if ( tOld.mCondition == aNew.mCondition ) return ;

                real tOldValue = 0.0, tNewValue = 0.0 ;
                const bool tConstant = ( tOld.mCondition == nullptr || tOld.mCondition->is_constant( tOldValue ) )
                                    && ( aNew.mCondition == nullptr || aNew.mCondition->is_constant( tNewValue ) );

                // Allow for rounding when converting temperatures from Celsius.
                const bool tEqual = std::isfinite( tOldValue - tNewValue ) && std::abs( tOldValue - tNewValue )
                    <= 1e-12 * std::max( std::abs( tOldValue ), std::abs( tNewValue ) );

                BELFEM_ERROR( tConstant && tEqual,
                    "Contradicting boundary conditions: %s and %s both prescribe the value at node %lu, but they are not equal constants",
                    tName( tOld ).c_str(),
                    tName( aNew ).c_str(),
                    ( long unsigned int ) aDof->mesh_basis()->id() );
            };

            auto tFind = [ aField ]( const mesh::Node * aNode ) -> Dof *
            {
                const id_t tID = aField->calculate_dof_id( aNode, 0 );
                if ( ! aField->dof_exists( tID ) ) return nullptr ;
                Dof * tDof = aField->dof( tID );
                if ( ! tDof->is_hanging() ) return tDof ;
                return tDof->number_of_sources() == 1 ? tDof->source( 0 ) : nullptr ;
            };

            for ( const id_t tID : aZeroSideSets )
            {
                for ( mesh::Facet * tFacet : aField->mesh()->sideset( tID )->facets() )
                {
                    for ( uint k = 0; k < tFacet->number_of_nodes(); ++k )
                    {
                        if ( Dof * tDof = tFind( tFacet->node( k ) ) ) tAdd( tDof, { nullptr, "the symmetry plane on sideset", tID } );
                    }
                }
            }

            for ( PhysicalBoundaryCondition * tCondition : aConditions )
            {
                if ( tCondition->type() == BoundaryConditionType::Dirichlet )
                {
                    for ( index_t k = 0; k < tCondition->dirichlet_dofs().size(); ++k )
                    {
                        tAdd( tCondition->dirichlet_dofs()( k ),
                              { tCondition, "the Dirichlet condition on sideset", tCondition->dirichlet_sidesets()( k ) } );
                    }
                }
                else if ( tCondition->type() == BoundaryConditionType::Bearing || tCondition->type() == BoundaryConditionType::Gauge )
                {
                    const char * tKind = tCondition->type() == BoundaryConditionType::Bearing ? "the bearing at point" : "the gauge at point" ;
                    for ( const id_t tID : tCondition->domains() )
                    {
                        if ( Dof * tDof = tFind( aField->bearing( tID )->node() ) ) tAdd( tDof, { tCondition, tKind, tID } );
                    }
                }
            }
        }
    }
}
