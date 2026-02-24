// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//

// SPDX-FileCopyrightText: Copyright © DuMux Project contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
// License information

/*!
 * \file
 * \ingroup NavierStokesTests
 * \brief Properties for a staggered-grid Navier–Stokes test problem
 *        with an analytical (manufactured) solution (Donea 2003).
 *
 * This file defines WHICH models, grids, and couplings are used.
 */

#ifndef DUMUX_SINCOS_TEST_PROPERTIES_HH
#define DUMUX_SINCOS_TEST_PROPERTIES_HH

//=============================================================================
// ========== CONFIGURATION MACROS (set via CMake) =========================
//=============================================================================

// Default to 2D Cartesian structured grid with uniform spacing
#ifndef GRIDTYPE
#define GRIDTYPE Dune::YaspGrid<2, Dune::EquidistantOffsetCoordinates<double, 2>>
#endif

// Navier–Stokes base model
#ifndef NAVIER_STOKES_MODEL
#define NAVIER_STOKES_MODEL NavierStokesMomentum
#endif

// Momentum discretization (velocity field)
#ifndef MOMENTUM_DISCRETIZATION_MODEL
#define MOMENTUM_DISCRETIZATION_MODEL FaceCenteredStaggeredModel
#endif

// Mass (continuity) discretization (pressure field)
#ifndef MASS_DISCRETIZATION_MODEL
#define MASS_DISCRETIZATION_MODEL CCTpfaModel
#endif

//=============================================================================
// ========== INCLUDE HEADERS ===============================================
//=============================================================================

// ----- DUNE core grid library
#include <dune/grid/yaspgrid.hh>

// Navier–Stokes momentum equation (velocity) on staggered grid
#include <dumux/freeflow/navierstokes/momentum/fcstaggered/model.hh>

// Navier–Stokes mass conservation (pressure) for single-phase flow
#include <dumux/freeflow/navierstokes/mass/1p/model.hh>

// Base classes for defining boundary conditions and sources
#include <dumux/freeflow/navierstokes/momentum/problem.hh>
#include <dumux/freeflow/navierstokes/mass/problem.hh>

#include <dumux/discretization/fcdiamond.hh>
#include <dumux/discretization/box.hh>
#include <dumux/discretization/method.hh>

// Discretization schemes
// - Face-centered staggered for velocity
// - Cell-centered TPFA for pressure
#include <dumux/discretization/fcstaggered.hh>
#include <dumux/discretization/cctpfa.hh>

// Material and fluid models
// Constant material properties, single-phase liquid
#include <dumux/material/components/constant.hh>
#include <dumux/material/fluidsystems/1pliquid.hh>

// Multi-domain coupling infrastructure
// Used to couple velocity and pressure systems
#include <dumux/multidomain/freeflow/couplingmanager.hh>
#include <dumux/multidomain/traits.hh>

// Adding CVFE/PQ1Bubble 
#include <dumux/discretization/pq1bubble.hh>
#include <dumux/discretization/fcdiamond.hh>
#include <dumux/discretization/pq1bubble/fvgridgeometry.hh>
#include <dumux/discretization/facecentered/diamond/fvgridgeometry.hh>

// ----- Material and fluid properties
#include <dumux/material/components/constant.hh>
#include <dumux/material/fluidsystems/1pliquid.hh>

// ----- Multi-domain coupling infrastructure
#include <dumux/multidomain/freeflow/couplingmanager.hh>
#include <dumux/multidomain/traits.hh>

// Models & Discretizations
#include <dumux/freeflow/navierstokes/mass/1p/model.hh>
#include <dumux/freeflow/navierstokes/momentum/problem.hh>
#include <dumux/freeflow/navierstokes/mass/problem.hh>

// Discretization specific headers
#include <dumux/discretization/fcstaggered.hh>
#include <dumux/discretization/cctpfa.hh>
#include <dumux/discretization/pq1bubble.hh>
#include <dumux/discretization/pq1bubble/fvgridgeometry.hh>
#include <dumux/freeflow/navierstokes/momentum/fcstaggered/model.hh>
#include <dumux/freeflow/navierstokes/momentum/cvfe/model.hh>
#include <dumux/discretization/facecentered/diamond/fvgridgeometry.hh>
// The actual problem definition (sources, BCs, analytical solution)
#include "problem.hh"

#include "fluxvariables_fcstag.hh"
#include "flux_cvfe.hh"

namespace Dumux::Properties {
//---------------------------------------------------------------
// TYPE TAGS
// Type tags tell DuMux which models belong together
//---------------------------------------------------------------
namespace TTag {

// Base tag for this test case
struct SincosTest {};

/// Type tag for the MOMENTUM (velocity) subproblem
/// - Solves: Navier–Stokes momentum equations for velocity field
/// - Discretization: Face-centered staggered (FCSTAG) or CVFE
/// - Inherits: Common settings from SincosTest + NavierStokesMomentum model
struct SincosTestMomentum
{
    using InheritsFrom = std::tuple<SincosTest, NAVIER_STOKES_MODEL, MOMENTUM_DISCRETIZATION_MODEL>;
};

/// Type tag for the MASS (pressure) subproblem
/// - Solves: Continuity equation (mass conservation) for pressure field
/// - Discretization: Cell-centered TPFA (CC-TPFA)
/// - Inherits: Common settings from SincosTest + NavierStokesMassOneP model
struct SincosTestMass
{
    using InheritsFrom = std::tuple<SincosTest, NavierStokesMassOneP, MASS_DISCRETIZATION_MODEL>;
};

} // end namespace TTag

//---------------------------------------------------------------
// FLUID SYSTEM DEFINITION
//---------------------------------------------------------------
// Defines physical properties of the fluid
template<class TypeTag>
struct FluidSystem<TypeTag, TTag::SincosTest>
{
private:
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

public:
    // Single-phase incompressible liquid with constant properties
    using type = FluidSystems::OnePLiquid<Scalar, Components::Constant<1, Scalar> >;
};

//---------------------------------------------------------------
// GRID DEFINITION
//---------------------------------------------------------------
// Use a 2D structured Cartesian grid with uniform spacing
template<class TypeTag>
struct Grid<TypeTag, TTag::SincosTest> { using type = Dune::YaspGrid<2, Dune::EquidistantOffsetCoordinates<GetPropType<TypeTag, Properties::Scalar>, 2> >; };

// Set the problem property
template<class TypeTag>
struct Problem<TypeTag, TTag::SincosTestMomentum>
{ using type = SincosTestProblem<TypeTag, Dumux::NavierStokesMomentumProblem<TypeTag>>; };

template<class TypeTag>
struct Problem<TypeTag, TTag::SincosTestMass>
{ using type = SincosTestProblem<TypeTag, Dumux::NavierStokesMassProblem<TypeTag>>; };

template<class TypeTag>
struct EnableGridGeometryCache<TypeTag, TTag::SincosTest> { static constexpr bool value = true; };
template<class TypeTag>
struct EnableGridFluxVariablesCache<TypeTag, TTag::SincosTest> { static constexpr bool value = true; };
template<class TypeTag>
struct EnableGridVolumeVariablesCache<TypeTag, TTag::SincosTest> { static constexpr bool value = true; };

//! The flux variables
//! Adaptive flux variables that choose the right implementation
template<class TypeTag>
struct FluxVariables<TypeTag, TTag::SincosTestMomentum>
{
private:
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    // Use the DiscretizationMethod tag from the GridGeometry
    using DiscMethod = typename GridGeometry::DiscretizationMethod;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    
public:
    // Added the missing '<' after std::conditional_t
    using type = std::conditional_t<
        std::is_same_v<DiscMethod, DiscretizationMethods::FCStaggered>,
        NavierStokesMomentumFCStaggeredVPPFluxVariables<TypeTag>,
        NavierStokesMomentumFluxVPPCVFE<GridGeometry, NumEqVector>
    >;
};


//---------------------------------------------------------------
// COUPLING MANAGER
//---------------------------------------------------------------
// Couples momentum (velocity) and mass (pressure) subdomains
template<class TypeTag>
struct CouplingManager<TypeTag, TTag::SincosTest>
{
    // Defines which subdomains are coupled
    using Traits = MultiDomainTraits<TTag::SincosTestMomentum, TTag::SincosTestMass>;

    // Manages data exchange and coupling terms
    using type = FreeFlowCouplingManager<Traits>;
};

} // end namespace Dumux::Properties

#endif // DUMUX_SINCOS_TEST_PROPERTIES_HH
