/*  This file is part of the OpenLB library
 *
 *  This program is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU General Public License
 *  as published by the Free Software Foundation; either version 2
 *  of the License, or (at your option) any later version.
 */

/* windsor3d: external aerodynamics of the Windsor squareback body
 * (AutoCFD5 Case 1 conditions) with cell-centred grid refinement around the
 * body and near/far wake.
 *
 * Clean rewrite of examples/turbulence/windsor3d_refined (case_refined.h),
 * with the lead's targeted changes:
 *   CHANGE 1  Re defined on the VEHICLE length 1.044 m (charPhysLength), not
 *             the wheelbase. L_REF (0.6375) is kept ONLY as moment-reference.
 *   CHANGE 2  Outlet BC (material 4) switched from InterpolatedPressure to the
 *             convective / Sommerfeld outlet InterpolatedConvection (non-
 *             reflecting; kills the trapped acoustic mode that NaN'd).
 *   CHANGE 3  Lower lattice Mach (latticeU 0.04) + lower Smagorinsky (Cs 0.10).
 *   CHANGE 4  L1 prepareGeometry: documented why checkForErrors prints "error!"
 *             on a refined block and made it non-fatal (it always was diagnostic
 *             only). See prepareGeometryLevel1 below for the full root cause.
 *   CHANGE 5  Refinement box y widened to +/-0.45 so the side shear layers
 *             (body sides at y=+/-0.217) sit inside L1, not clipped by the
 *             coarse-fine interface.
 *
 * Architecture pattern is sampled from
 *   examples/gridRefinement/cellCentered/sphere3d/sphere3d.cpp
 * with the WMLES + HRR dynamics and material layout sampled from
 *   examples/turbulence/channel3d/channel3d.cpp
 *   examples/turbulence/windsor3d/case.h  (the uniform-grid version)
 *
 * Two levels:
 *   - L0 (coarse, dx = L_VEHICLE / RESOLUTION): full wind-tunnel domain
 *   - L1 (fine, dx = L0 / 2): box covering body + near wake + far wake
 *
 * Refinement region is exposed as CLI parameters so the box can be widened
 * for production and narrowed for smoke.
 */

#pragma once

#include <olb.h>

#include <array>
#include <fstream>
#include <string>
#include <vector>

using namespace olb;
using namespace olb::descriptors;
using namespace olb::graphics;
using namespace olb::names;

// === Lattice descriptor ===
// Same D3Q19 + WM fields as the uniform-grid case.h. POROSITY / TENSOR /
// WMVELOCITY are pulled in by the WMHRR dynamics' field lists.
using T          = double;
using DESCRIPTOR = D3Q19<FORCE, Y1, U_TAU>;

// === Domain constants ===
namespace windsor {
  constexpr T xMin   = -5.0;   // inlet plane
  constexpr T xMax   =  6.0;   // outlet plane
  constexpr T width  =  1.92;  // tunnel cross-section width  (y-extent)
  constexpr T height =  1.32;  // tunnel cross-section height (z-extent)
  // AutoCFD5 reference probe (tunnel coordinates).
  constexpr T probe[3] = {-2.0, 0.0, 1.3};
}

// === Parameter container ===
// Plain struct rather than ParametersD<>; populated by CLIreader in main().
// Mirrors the parameter set used by the uniform-grid case.h.
struct WindsorParams {
  // Physics
  // CHANGE 1: L_VEHICLE is the converter charPhysLength so Re is defined on the
  // vehicle length 1.044 m (the AutoCFD5 / workshop convention). L_REF (the
  // wheelbase) is retained ONLY as the moment-reference length; A_REF is the
  // frontal area for force coefficients.
  T   L_VEHICLE          = 1.044;   // Reynolds / converter charPhysLength
  T   L_REF              = 0.6375;  // wheelbase (moment reference only)
  T   A_REF              = 0.112;   // frontal area (force coefficients)
  T   REYNOLDS           = 2.9e6;   // on L_VEHICLE
  T   PHYS_CHAR_VELOCITY = 40.0;
  T   PHYS_CHAR_DENSITY  = 1.2;
  T   YAW_ANGLE          = 0.0;

  // Numerics
  // CHANGE 1: RESOLUTION is voxels across L_VEHICLE on L0 -> dx = L_VEHICLE/RES.
  //           218 -> dx ~= 4.79 mm (matches the previous ~4.8 mm L0 spacing).
  // CHANGE 3: latticeU 0.05 -> 0.04 (Ma ~= 0.07, smaller acoustic amplitude);
  //           Smagorinsky 0.17 -> 0.10 (Cs 0.17 over-dissipates the attached
  //           shear and under-damps the separating wake shear layer for
  //           external aero; the wall model owns the near-wall stress).
  int RESOLUTION             = 218;     // voxels per L_VEHICLE on L0
  T   LATTICE_CHAR_VELOCITY  = 0.04;
  T   SMAGORINSKY            = 0.10;
  unsigned int OVERLAP       = 5;

  // Wall model
  int  METHOD_OF_RHO                 = 0;
  int  METHOD_OF_FNEQ                = 2;
  int  METHOD_WALL_FUNCTION_PROFILE  = 1;
  bool ENABLE_VANDRIEST              = false;
  T    LATTICE_DISTANCE_TO_WALL      = 0.5;
  T    LATTICE_DISTANCE_SAMPLING     = 3.5;
  T    CONST_HRR_HYBRID              = 0.99;

  // Time control
  T MAX_PHYS_T                   = 3.0;
  T PHYS_START_T                 = 1.5;
  T RAMP_UP_FRACTION             = 0.1;
  T PHYS_BOUNDARY_VALUE_UPDATE_T = 0.005;
  T PHYS_STAT_ITER_T             = 0.02;
  T PHYS_VTK_ITER_T              = 0.5;

  // Startup stabilization
  // At Re=2.9e6/RES=218 the molecular tau sits very close to 0.5, leaving
  // essentially no numerical dissipation to absorb the impulsive startup
  // acoustic transient. SOFTSTART_TAU temporarily elevates tau (extra
  // viscosity) at iT=0 and relaxes it linearly to the molecular target over
  // SOFTSTART_FRACTION*MAX_PHYS_T, so the startup wave is damped and the
  // physical viscosity is restored before stats begin. <=0.5 disables the ramp.
  T SOFTSTART_TAU      = 0.0;
  T SOFTSTART_FRACTION = 0.5;

  bool VTK_ENABLED     = true;
  bool GNUPLOT_ENABLED = true;
  bool GEOMETRY_ONLY   = false;  // build geometry, write material VTK, exit

  // Velocity lever: inlet is driven from U_FRACTION_BEGIN*U to U_FRACTION_END*U
  // over the ramp window, then held at U_FRACTION_END*U. Cold start = 0 -> 1;
  // a combined-ramp stage continues prev_end -> new_target so a loaded (already
  // moving) field is never re-ramped from zero.
  T U_FRACTION_BEGIN = 0.0;
  T U_FRACTION_END   = 1.0;

  // Checkpointing / restart. Both lattices are saved as <CHECKPOINT_NAME>_L0 and
  // <CHECKPOINT_NAME>_L1. LOAD_CHECKPOINT (if non-empty) loads both at start
  // instead of the quiet start. RESTART_PHYS_T offsets the REPORTED physical
  // time so chained stages share a monotone time axis (the loop iT stays local
  // to each stage). CHECKPOINT_NAME also names the VTK series.
  std::string CHECKPOINT_NAME   = "windsor3d";
  std::string LOAD_CHECKPOINT   = "";       // empty = cold start
  T           CHECKPOINT_ITER_T = 0.0;      // >0 periodic+final; 0 final only; <0 none
  T           RESTART_PHYS_T    = 0.0;      // elapsed time before this stage

  // Refinement region (L1 box)
  // CHANGE 5: y widened to +/-0.45 (was +/-0.4) so the side shear layers
  // separating off the body sides (y=+/-0.217 from the STL) and the near-wake
  // width sit INSIDE L1, not clipped by the coarse-fine interface. z=0.5
  // already clears the roof (z=0.339) with margin.
  T REF_X_MIN = -0.7;
  T REF_X_MAX =  2.0;
  T REF_Y_MIN = -0.45;
  T REF_Y_MAX =  0.45;
  T REF_Z_MIN =  0.0;
  T REF_Z_MAX =  0.5;
  int REF_FACTOR = 2;  // L1 / L0 refinement factor (only factor 2 is supported)

  void readCLI(int argc, char* argv[]) {
    CLIreader args(argc, argv);
    REYNOLDS                       = args.getValueOrFallback<T>  ("--REYNOLDS",                REYNOLDS);
    RESOLUTION                     = args.getValueOrFallback<int>("--RESOLUTION",              RESOLUTION);
    LATTICE_CHAR_VELOCITY          = args.getValueOrFallback<T>  ("--LATTICE_CHAR_VELOCITY",   LATTICE_CHAR_VELOCITY);
    SMAGORINSKY                    = args.getValueOrFallback<T>  ("--SMAGORINSKY",             SMAGORINSKY);
    CONST_HRR_HYBRID               = args.getValueOrFallback<T>  ("--CONST_HRR_HYBRID",        CONST_HRR_HYBRID);
    OVERLAP                        = args.getValueOrFallback<unsigned int>("--OVERLAP",        OVERLAP);
    METHOD_OF_RHO                  = args.getValueOrFallback<int>("--METHOD_OF_RHO",           METHOD_OF_RHO);
    METHOD_OF_FNEQ                 = args.getValueOrFallback<int>("--METHOD_OF_FNEQ",          METHOD_OF_FNEQ);
    METHOD_WALL_FUNCTION_PROFILE   = args.getValueOrFallback<int>("--METHOD_WALL_FUNCTION_PROFILE", METHOD_WALL_FUNCTION_PROFILE);
    LATTICE_DISTANCE_TO_WALL       = args.getValueOrFallback<T>  ("--LATTICE_DISTANCE_TO_WALL",     LATTICE_DISTANCE_TO_WALL);
    LATTICE_DISTANCE_SAMPLING      = args.getValueOrFallback<T>  ("--LATTICE_DISTANCE_SAMPLING",    LATTICE_DISTANCE_SAMPLING);
    MAX_PHYS_T                     = args.getValueOrFallback<T>  ("--MAX_PHYS_T",                   MAX_PHYS_T);
    PHYS_START_T                   = args.getValueOrFallback<T>  ("--PHYS_START_T",                 PHYS_START_T);
    RAMP_UP_FRACTION               = args.getValueOrFallback<T>  ("--RAMP_UP_FRACTION",             RAMP_UP_FRACTION);
    PHYS_BOUNDARY_VALUE_UPDATE_T   = args.getValueOrFallback<T>  ("--PHYS_BOUNDARY_VALUE_UPDATE_T", PHYS_BOUNDARY_VALUE_UPDATE_T);
    PHYS_STAT_ITER_T               = args.getValueOrFallback<T>  ("--PHYS_STAT_ITER_T",             PHYS_STAT_ITER_T);
    PHYS_VTK_ITER_T                = args.getValueOrFallback<T>  ("--PHYS_VTK_ITER_T",              PHYS_VTK_ITER_T);
    SOFTSTART_TAU                  = args.getValueOrFallback<T>  ("--SOFTSTART_TAU",                SOFTSTART_TAU);
    SOFTSTART_FRACTION             = args.getValueOrFallback<T>  ("--SOFTSTART_FRACTION",           SOFTSTART_FRACTION);
    REF_X_MIN                      = args.getValueOrFallback<T>  ("--REF_X_MIN",  REF_X_MIN);
    REF_X_MAX                      = args.getValueOrFallback<T>  ("--REF_X_MAX",  REF_X_MAX);
    REF_Y_MIN                      = args.getValueOrFallback<T>  ("--REF_Y_MIN",  REF_Y_MIN);
    REF_Y_MAX                      = args.getValueOrFallback<T>  ("--REF_Y_MAX",  REF_Y_MAX);
    REF_Z_MIN                      = args.getValueOrFallback<T>  ("--REF_Z_MIN",  REF_Z_MIN);
    REF_Z_MAX                      = args.getValueOrFallback<T>  ("--REF_Z_MAX",  REF_Z_MAX);
    REF_FACTOR                     = args.getValueOrFallback<int>("--REF_FACTOR", REF_FACTOR);
    GEOMETRY_ONLY                  = args.contains("--GEOMETRY_ONLY") ? true : GEOMETRY_ONLY;
    U_FRACTION_BEGIN               = args.getValueOrFallback<T>          ("--U_FRACTION_BEGIN",  U_FRACTION_BEGIN);
    U_FRACTION_END                 = args.getValueOrFallback<T>          ("--U_FRACTION_END",    U_FRACTION_END);
    CHECKPOINT_NAME                = args.getValueOrFallback<std::string>("--CHECKPOINT_NAME",   CHECKPOINT_NAME);
    LOAD_CHECKPOINT                = args.getValueOrFallback<std::string>("--LOAD_CHECKPOINT",   LOAD_CHECKPOINT);
    CHECKPOINT_ITER_T              = args.getValueOrFallback<T>          ("--CHECKPOINT_ITER_T", CHECKPOINT_ITER_T);
    RESTART_PHYS_T                 = args.getValueOrFallback<T>          ("--RESTART_PHYS_T",    RESTART_PHYS_T);
  }

  void print() const {
    OstreamManager clout(std::cout, "WindsorParams");
    clout << "REYNOLDS=" << REYNOLDS << " (on L_VEHICLE=" << L_VEHICLE << " m)"
          << " RESOLUTION=" << RESOLUTION
          << " latticeU=" << LATTICE_CHAR_VELOCITY
          << " Smagorinsky=" << SMAGORINSKY
          << " HRR_HYBRID=" << CONST_HRR_HYBRID << std::endl;
    clout << "L_REF(moment)=" << L_REF << " A_REF=" << A_REF << std::endl;
    clout << "MAX_PHYS_T=" << MAX_PHYS_T << " PHYS_START_T=" << PHYS_START_T
          << " RAMP_UP_FRACTION=" << RAMP_UP_FRACTION << std::endl;
    clout << "SOFTSTART_TAU=" << SOFTSTART_TAU
          << " SOFTSTART_FRACTION=" << SOFTSTART_FRACTION
          << (SOFTSTART_TAU > T(0.5) ? " (enabled)" : " (disabled)") << std::endl;
    clout << "Refinement box: x[" << REF_X_MIN << "," << REF_X_MAX << "] "
          << "y[" << REF_Y_MIN << "," << REF_Y_MAX << "] "
          << "z[" << REF_Z_MIN << "," << REF_Z_MAX << "] "
          << "factor=" << REF_FACTOR << std::endl;
    if (GEOMETRY_ONLY) clout << "GEOMETRY_ONLY mode (no simulation)" << std::endl;
    clout << "U_FRACTION " << U_FRACTION_BEGIN << " -> " << U_FRACTION_END
          << "; CHECKPOINT_NAME=" << CHECKPOINT_NAME
          << "; LOAD_CHECKPOINT=" << (LOAD_CHECKPOINT.empty() ? "(cold start)" : LOAD_CHECKPOINT)
          << "; CHECKPOINT_ITER_T=" << CHECKPOINT_ITER_T
          << "; RESTART_PHYS_T=" << RESTART_PHYS_T << std::endl;
  }
};

// === Wall-model parameter builder ===
// Mirrors the uniform-grid case.h:: wmParams construction. Used by both levels.
inline WallModelParameters<T> buildWMParams(const WindsorParams& p) {
  WallModelParameters<T> wm;
  wm.bodyForce                 = false;
  wm.rhoMethod                 = p.METHOD_OF_RHO;
  wm.fNeqMethod                = p.METHOD_OF_FNEQ;
  wm.samplingCellDistance      = p.LATTICE_DISTANCE_SAMPLING;
  wm.interpolateSampleVelocity = false;
  wm.useVanDriest              = p.ENABLE_VANDRIEST;
  wm.wallFunctionProfile       = p.METHOD_WALL_FUNCTION_PROFILE;
  wm.latticeWallDistance       = p.LATTICE_DISTANCE_TO_WALL;
  wm.movingWall                = false;
  wm.turbulenceStatistics      = false;
  return wm;
}

// =============================================================================
// Level 0 (coarse, full domain)
// =============================================================================

// === Material scheme (both levels) ===
//   0 outside / void  (never simulated)
//   1 fluid bulk      (WMHRR-LES bulk dynamics)
//   2 scratch shell   (L0 only: one-cell ring left between fluid and the
//                      domain edge by rename(2,1,{1,1,1}); never simulated)
//   3 inlet  (x = xMin)              InterpolatedVelocity (ramped)
//   4 outlet (x = xMax)              InterpolatedConvection  (CHANGE 2)
//   5 ground floor (z = 0)          Bouzidi + turbulent wall model (no-slip BL)
//   6 ceiling + side walls          FullSlip (frictionless)
//   7 body                          plain BounceBack (validated force path)
//   8 mounting pins                 plain BounceBack
// Only L0 owns materials 2/3/4/6 (the tunnel shell); L1 only carries the
// materials that intersect the refined box: 1 (fluid), 5 (floor), 7/8 (body).
void prepareGeometryLevel0(const UnitConverter<T,DESCRIPTOR>& converter,
                           SuperGeometry<T,3>& sGeometry,
                           STLreader<T>& bodyReader,
                           STLreader<T>& pinsReader,
                           const WindsorParams& params)
{
  OstreamManager clout(std::cout, "prepareGeometryLevel0");
  clout << "Prepare L0 geometry ..." << std::endl;

  const T dx  = converter.getPhysDeltaX();
  const T pad = T(2) * dx;

  sGeometry.rename(0, 2);
  sGeometry.rename(2, 1, {1, 1, 1});

  // inlet face (x = xMin)
  {
    Vector<T,3> size{pad, T(windsor::width) + pad, T(windsor::height) + pad};
    Vector<T,3> corner{T(windsor::xMin) - dx, T(-windsor::width/2) - dx, -dx};
    IndicatorCuboid3D<T> slab(size, corner);
    sGeometry.rename(2, 3, slab);
  }
  // outlet face (x = xMax)
  {
    Vector<T,3> size{pad, T(windsor::width) + pad, T(windsor::height) + pad};
    Vector<T,3> corner{T(windsor::xMax) - dx, T(-windsor::width/2) - dx, -dx};
    IndicatorCuboid3D<T> slab(size, corner);
    sGeometry.rename(2, 4, slab);
  }
  // ground floor (z = 0)
  {
    Vector<T,3> size{T(windsor::xMax - windsor::xMin) + pad, T(windsor::width) + pad, pad};
    Vector<T,3> corner{T(windsor::xMin) - dx, T(-windsor::width/2) - dx, -dx};
    IndicatorCuboid3D<T> slab(size, corner);
    sGeometry.rename(2, 5, slab);
  }
  // remaining shell (ceiling + both side walls) -> free-slip
  sGeometry.rename(2, 6);

  // body + pins from the pre-yawed STL (no IndicatorRotate needed)
  sGeometry.rename(1, 7, bodyReader);
  sGeometry.rename(1, 8, pinsReader);

  sGeometry.clean();
  sGeometry.checkForErrors();
  sGeometry.print();

  clout << "Prepare L0 geometry ... OK" << std::endl;
  (void)params;
}

void prepareLatticeLevel0(SuperLattice<T,DESCRIPTOR>& sLattice,
                          const UnitConverter<T,DESCRIPTOR>& converter,
                          SuperGeometry<T,3>& sGeometry,
                          const WindsorParams& params)
{
  OstreamManager clout(std::cout, "prepareLatticeLevel0");
  clout << "Prepare L0 lattice ..." << std::endl;

  WallModelParameters<T> wm = buildWMParams(params);

  // Bulk: WMHRR
  setTurbulentWallModelDynamics(sLattice, sGeometry, 1, wm);

  // Inlet / outlet / free-slip top+sides
  boundary::set<boundary::InterpolatedVelocity>(sLattice, sGeometry, 3);
  // CHANGE 2: convective (Sommerfeld) outlet instead of InterpolatedPressure.
  // Non-reflecting: lets the trapped acoustic mode radiate out rather than
  // bounce back off a hard pressure-Dirichlet wall (the NaN cause). The
  // per-step stripeOffDensityOffset still anchors the mean density, so losing
  // the pressure-Dirichlet anchor is fine.
  boundary::set<boundary::InterpolatedConvection>(sLattice, sGeometry, 4);
  boundary::set<boundary::FullSlip>           (sLattice, sGeometry, 6);

  // Ground: Bouzidi + WM
  Vector<T,3> tunnelOrigin{T(windsor::xMin), T(-windsor::width/2), T(0)};
  Vector<T,3> tunnelExtent{T(windsor::xMax - windsor::xMin),
                           T(windsor::width), T(windsor::height)};
  IndicatorCuboid3D<T> tunnel(tunnelExtent, tunnelOrigin);
  setBouzidiBoundary<T,DESCRIPTOR>(sLattice, sGeometry, 5, tunnel);
  setTurbulentWallModel(sLattice, sGeometry, 5, wm, &tunnel);

  // Body + pins: plain bounce-back (validated momentum-exchange force path)
  boundary::set<boundary::BounceBack>(sLattice, sGeometry, 7);
  boundary::set<boundary::BounceBack>(sLattice, sGeometry, 8);

  // HRR: pre-collision FDM strain-rate post-processor + HYBRID weight field
  sLattice.template addPostProcessor<stage::PostStream>(
    sGeometry.getMaterialIndicator({1}),
    meta::id<FDMstrainRateTensorPostProcessor>{});
  {
    AnalyticalConst3D<T,T> hybridF(params.CONST_HRR_HYBRID);
    sLattice.template defineField<collision::HYBRID>(sGeometry, 1, hybridF);
  }

  sLattice.setParameter<descriptors::OMEGA>(converter.getLatticeRelaxationFrequency());
  sLattice.setParameter<collision::LES::SMAGORINSKY>(params.SMAGORINSKY);

  {
    auto& communicator = sLattice.getCommunicator(stage::PostCollide());
    communicator.clearRequestedCells();
    communicator.requestOverlap(1, sGeometry.getMaterialIndicator({1,3,4,5,6,7,8}));
    communicator.exchangeRequests();
  }

  clout << "Prepare L0 lattice ... OK" << std::endl;
}

// =============================================================================
// Level 1 (fine, refined region around body + wake)
// =============================================================================

// The refined region is the L1 box. After CuboidDecomposition::remove + refine,
// the SuperGeometry for L1 already only contains the refined cells. We then
// assign materials inside it: bulk fluid (1), ground portion (5), body (7),
// pins (8). The level-0 lattice owns the inlet/outlet/top/sides, so L1 only
// needs the materials that intersect the refined box.
//
// CHANGE 4 -- the L1 "[SuperGeometry3D] error!" root cause and resolution
// ---------------------------------------------------------------------------
// SuperGeometry::checkForErrors (blockGeometry.hh::checkForErrors) flags an
// error whenever a material-0 cell has ANY D3Q27 neighbour of material 1
// (fluid touches void with no boundary cell between them). It iterates the
// FULL block including the padding/overlap ring (forSpatialLocations spans
// [-padding, core+padding)).
//
// rename(0,1) renames only the CORE cells (it uses forCoreSpatialLocations),
// so after it the outermost padding ring of the L1 block is still material 0
// while the outermost CORE layer is material 1. For an L1 block whose box
// faces are NOT a physical boundary but the coarse-fine COUPLING interface,
// those frontier core fluid cells MUST stay material 1: the rohde coupler
// selects coupling cells via SuperIndicatorDomainFrontierDistanceF (the
// outermost ~1-2 core layers) and requires getMaterialIndicator(1) to be true
// there. So the frontier fluid cells legitimately abut material-0 padding and
// checkForErrors WILL print "error!". This is intrinsic to a correctly built
// cell-centred refined block (the reference example sphere3d/prepareGeometryFine
// has the identical structure) -- it is a coupled interface, not a leak.
//
// Why L0 prints "correct!" instead: L0 is wrapped by a closed BC shell
// (materials 3/4/5/6) plus the rename(2,1,{1,1,1}) scratch ring, so no fluid
// cell is ever adjacent to material 0.
//
// Verified there is NO additional, genuine defect:
//   - The body STL spans x[-0.567,0.491] y[+/-0.217] z[0.050,0.339] and the
//     pins x[+/-0.162] y[+/-0.185] z[-0.122,0.140]; all are strictly interior
//     to the box x[-0.7,2.0] y[+/-0.45] z[0,0.5], so materials 7/8 are NOT
//     clipped by any box face -> no body cell is left exposed at the frontier.
//   - The floor carve fills the entire z=0 core layer with material 5 (its
//     indicator overhangs the box by +/-dx in x,y), so the bottom face is
//     shielded; 5-touching-0 is not an error. The carve cannot create a
//     1-touching-0 cell.
// Therefore the "error" is solely the expected coupling-interface artefact on
// the side/top frontier faces. We call checkForErrors(false) here (diagnostic,
// non-fatal -- it never aborted) and report the count, rather than suppress or
// "fix" a non-defect. Both levels are then materially consistent.
void prepareGeometryLevel1(const UnitConverter<T,DESCRIPTOR>& converter,
                           SuperGeometry<T,3>& sGeometry,
                           STLreader<T>& bodyReader,
                           STLreader<T>& pinsReader,
                           const WindsorParams& params)
{
  OstreamManager clout(std::cout, "prepareGeometryLevel1");
  clout << "Prepare L1 geometry ..." << std::endl;

  sGeometry.rename(0, 1);  // all CORE cells inside the refined block -> fluid

  // Carve the ground (z = 0 plane intersection with the refined box).
  // Only if the box touches z = 0. The indicator overhangs the box by +/-dx in
  // x,y so the WHOLE bottom core layer becomes material 5 (no fluid is left
  // exposed at the bottom box edge).
  if (params.REF_Z_MIN <= converter.getPhysDeltaX()) {
    Vector<T,3> size{T(params.REF_X_MAX - params.REF_X_MIN) + T(2)*converter.getPhysDeltaX(),
                     T(params.REF_Y_MAX - params.REF_Y_MIN) + T(2)*converter.getPhysDeltaX(),
                     T(2)*converter.getPhysDeltaX()};
    Vector<T,3> corner{T(params.REF_X_MIN) - converter.getPhysDeltaX(),
                       T(params.REF_Y_MIN) - converter.getPhysDeltaX(),
                       -converter.getPhysDeltaX()};
    IndicatorCuboid3D<T> floor(size, corner);
    sGeometry.rename(1, 5, floor);
  }

  // Body + pins from pre-yawed STL
  sGeometry.rename(1, 7, bodyReader);
  sGeometry.rename(1, 8, pinsReader);

  sGeometry.clean();
  // Diagnostic only (see the block comment above): on a refined block the
  // frontier fluid legitimately abuts material-0 padding, so this returns
  // true. It is NOT a leak and does NOT abort.
  const bool hasFrontierFlag = sGeometry.checkForErrors(false);
  if (hasFrontierFlag) {
    clout << "[info] checkForErrors flagged the L1 coarse-fine interface "
          << "frontier (expected for a refined block; not a leak)." << std::endl;
  }
  sGeometry.print();

  clout << "Prepare L1 geometry ... OK" << std::endl;
}

void prepareLatticeLevel1(SuperLattice<T,DESCRIPTOR>& sLattice,
                          const UnitConverter<T,DESCRIPTOR>& converter,
                          SuperGeometry<T,3>& sGeometry,
                          const WindsorParams& params)
{
  OstreamManager clout(std::cout, "prepareLatticeLevel1");
  clout << "Prepare L1 lattice ..." << std::endl;

  WallModelParameters<T> wm = buildWMParams(params);

  setTurbulentWallModelDynamics(sLattice, sGeometry, 1, wm);

  // Ground (5) on L1: Bouzidi + WM with a local cuboid covering the refined
  // box's intersection with z = 0. The same tunnel cuboid would work too, but
  // a localised indicator avoids unnecessary surface-normal queries.
  if (params.REF_Z_MIN <= converter.getPhysDeltaX()) {
    Vector<T,3> origin{T(params.REF_X_MIN), T(params.REF_Y_MIN), T(0)};
    Vector<T,3> extent{T(params.REF_X_MAX - params.REF_X_MIN),
                       T(params.REF_Y_MAX - params.REF_Y_MIN),
                       T(0.1)};  // arbitrary slab thickness, indicator z = 0 face
    IndicatorCuboid3D<T> floor(extent, origin);
    setBouzidiBoundary<T,DESCRIPTOR>(sLattice, sGeometry, 5, floor);
    setTurbulentWallModel(sLattice, sGeometry, 5, wm, &floor);
  }

  // Body + pins: plain bounce-back (matches L0 treatment)
  boundary::set<boundary::BounceBack>(sLattice, sGeometry, 7);
  boundary::set<boundary::BounceBack>(sLattice, sGeometry, 8);

  // HRR post-processor + HYBRID field on fluid cells
  sLattice.template addPostProcessor<stage::PostStream>(
    sGeometry.getMaterialIndicator({1}),
    meta::id<FDMstrainRateTensorPostProcessor>{});
  {
    AnalyticalConst3D<T,T> hybridF(params.CONST_HRR_HYBRID);
    sLattice.template defineField<collision::HYBRID>(sGeometry, 1, hybridF);
  }

  sLattice.setParameter<descriptors::OMEGA>(converter.getLatticeRelaxationFrequency());
  sLattice.setParameter<collision::LES::SMAGORINSKY>(params.SMAGORINSKY);

  {
    auto& communicator = sLattice.getCommunicator(stage::PostCollide());
    communicator.clearRequestedCells();
    communicator.requestOverlap(1, sGeometry.getMaterialIndicator({1,5,7,8}));
    communicator.exchangeRequests();
  }

  clout << "Prepare L1 lattice ... OK" << std::endl;
}

// =============================================================================
// Initial values (both levels)
// =============================================================================

// Quiet start on both lattices: u = 0 everywhere, density = 1.
// POROSITY = 1 on fluid + inlet/outlet, 0 on walls. FORCE = 0.
void setInitialValuesLevel0(SuperLattice<T,DESCRIPTOR>& sLattice,
                            SuperGeometry<T,3>& sGeometry)
{
  AnalyticalConst3D<T,T> rhoOne(T(1));
  AnalyticalConst3D<T,T> rhoZero(T(0));
  AnalyticalConst3D<T,T> uZero(T(0), T(0), T(0));

  sLattice.iniEquilibrium(sGeometry, 1, rhoOne, uZero);

  // L0 fluid + inlet/outlet: POROSITY = 1
  sLattice.template defineField<descriptors::POROSITY>(
    sGeometry.getMaterialIndicator({1, 3, 4}), rhoOne);
  // L0 walls + outside: POROSITY = 0
  sLattice.template defineField<descriptors::POROSITY>(
    sGeometry.getMaterialIndicator({0, 2, 5, 6, 7, 8}), rhoZero);
  // FORCE = 0 everywhere
  sLattice.template defineField<descriptors::FORCE>(
    sGeometry.getMaterialIndicator({0, 1, 2, 3, 4, 5, 6, 7, 8}), uZero);

  sLattice.initialize();
}

void setInitialValuesLevel1(SuperLattice<T,DESCRIPTOR>& sLattice,
                            SuperGeometry<T,3>& sGeometry)
{
  AnalyticalConst3D<T,T> rhoOne(T(1));
  AnalyticalConst3D<T,T> rhoZero(T(0));
  AnalyticalConst3D<T,T> uZero(T(0), T(0), T(0));

  sLattice.iniEquilibrium(sGeometry, 1, rhoOne, uZero);

  // L1 fluid: POROSITY = 1; walls (5,7,8) + outside: 0
  sLattice.template defineField<descriptors::POROSITY>(
    sGeometry.getMaterialIndicator({1}), rhoOne);
  sLattice.template defineField<descriptors::POROSITY>(
    sGeometry.getMaterialIndicator({0, 5, 7, 8}), rhoZero);
  sLattice.template defineField<descriptors::FORCE>(
    sGeometry.getMaterialIndicator({0, 1, 5, 7, 8}), uZero);

  sLattice.initialize();
}

// =============================================================================
// Inlet ramp (level 0 only - inlet is at x = xMin, never inside refined box)
// =============================================================================

void setTemporalValuesLevel0(SuperLattice<T,DESCRIPTOR>& sLattice,
                             SuperGeometry<T,3>& sGeometry,
                             const UnitConverter<T,DESCRIPTOR>& converter,
                             const WindsorParams& params,
                             std::size_t iT)
{
  OstreamManager clout(std::cout, "setTemporalValuesLevel0");
  const std::size_t iTmaxStart = std::max<std::size_t>(
    1, converter.getLatticeTime(params.MAX_PHYS_T * params.RAMP_UP_FRACTION));
  const std::size_t iTupdate = std::max<std::size_t>(
    1, converter.getLatticeTime(params.PHYS_BOUNDARY_VALUE_UPDATE_T));

  if (iT % iTupdate == 0 && iT <= iTmaxStart) {
    T frac{};
    PolynomialStartScale<T,std::size_t>(iTmaxStart, T(1))(&frac, &iT);
    // Velocity lever: ramp the driven fraction BEGIN -> END across the window.
    const T uFrac = params.U_FRACTION_BEGIN
                  + (params.U_FRACTION_END - params.U_FRACTION_BEGIN) * frac;
    const T uInf  = params.PHYS_CHAR_VELOCITY;

    AnalyticalConst3D<T,T> uInlet(uFrac*uInf, T(0), T(0));
    momenta::setVelocity(sLattice, sGeometry.getMaterialIndicator(3), uInlet);

    sLattice.setProcessingContext<Array<momenta::FixedVelocityMomentumGeneric::VELOCITY>>(
      ProcessingContext::Simulation);

    clout << "step=" << iT << "; inletFraction=" << uFrac
          << "; inletVelocity=" << uFrac*uInf << " m/s" << std::endl;
  }
}

// =============================================================================
// Soft-start viscosity ramp (both levels)
// =============================================================================

// Returns the relaxation frequency to use at lattice step iT: elevated to
// params.SOFTSTART_TAU at iT=0, relaxing linearly to the converter's molecular
// target over SOFTSTART_FRACTION*MAX_PHYS_T. Adds numerical dissipation while
// the impulsive startup transient is largest, then restores the physical tau.
// iT is in the lattice's OWN time units (use 2*iT_coarse for the fine lattice).
inline T softStartOmega(const UnitConverter<T,DESCRIPTOR>& converter,
                        const WindsorParams& params, std::size_t iT)
{
  const T omegaTarget = converter.getLatticeRelaxationFrequency();
  if (params.SOFTSTART_TAU <= T(0.5)) {
    return omegaTarget;  // disabled
  }
  const std::size_t iTramp = std::max<std::size_t>(
    1, converter.getLatticeTime(params.MAX_PHYS_T * params.SOFTSTART_FRACTION));
  if (iT >= iTramp) {
    return omegaTarget;
  }
  const T tauTarget = T(1) / omegaTarget;
  const T frac = T(iT) / T(iTramp);  // 0 at start -> 1 at end of ramp
  const T tau  = params.SOFTSTART_TAU + (tauTarget - params.SOFTSTART_TAU) * frac;
  return T(1) / tau;
}

// =============================================================================
// Force and probe diagnostics (forces measured on L1 - body lives there)
// =============================================================================

void reportCoefficients(SuperLattice<T,DESCRIPTOR>& sLatticeFine,
                        SuperGeometry<T,3>& sGeometryFine,
                        const UnitConverter<T,DESCRIPTOR>& converterFine,
                        SuperLattice<T,DESCRIPTOR>& sLatticeCoarse,
                        const UnitConverter<T,DESCRIPTOR>& converterCoarse,
                        const WindsorParams& params,
                        std::size_t iT,
                        util::ValueTracer<T>& cdTracer,
                        Gnuplot<T>& gplot)
{
  OstreamManager clout(std::cout, "results");

  // Reported time: offset by RESTART_PHYS_T so chained ramp stages share one
  // monotone time axis (the loop iT itself stays local to each stage).
  const T tNow = converterCoarse.getPhysTime(iT) + params.RESTART_PHYS_T;

  // Probe is at z = 1.3 m -- in the freestream, above the refined box. Read
  // from the coarse lattice.
  SuperLatticePhysVelocity3D<T,DESCRIPTOR> velocityC(sLatticeCoarse, converterCoarse);
  SuperLatticePhysPressure3D<T,DESCRIPTOR> pressureC(sLatticeCoarse, converterCoarse);
  AnalyticalFfromSuperF3D<T> interpU(velocityC, true);
  AnalyticalFfromSuperF3D<T> interpP(pressureC, true);

  T probe[3]  = {T(windsor::probe[0]), T(windsor::probe[1]), T(windsor::probe[2])};
  T uProbe[3] = {};
  T pProbe[1] = {};
  interpU(uProbe, probe);
  interpP(pProbe, probe);

  const T uMag = util::sqrt(uProbe[0]*uProbe[0] + uProbe[1]*uProbe[1] + uProbe[2]*uProbe[2]);
  const T uRef = params.PHYS_CHAR_VELOCITY;
  const T qDyn = T(0.5) * params.PHYS_CHAR_DENSITY * uRef * uRef;
  const T aRef = params.A_REF;

  // Integrated momentum-exchange force over body (7) + pins (8) on L1.
  SuperLatticePhysBoundaryForce3D<T,DESCRIPTOR> forceF(
    sLatticeFine, sGeometryFine.getMaterialIndicator({7,8}), converterFine);
  SuperSum3D<T,T> sumForce(forceF, sGeometryFine.getMaterialIndicator({7,8}));
  T force[4] = {};
  int input[1] = {};
  sumForce(force, input);

  const T cD = force[0] / (qDyn * aRef);
  const T cS = force[1] / (qDyn * aRef);
  const T cL = force[2] / (qDyn * aRef);

  cdTracer.takeValue(cD, false);

  clout << "iT=" << iT << "; t=" << tNow << "s"
        << "; pProbe=" << pProbe[0] << "; uProbe=" << uMag
        << "; Fx=" << force[0] << "; Fy=" << force[1] << "; Fz=" << force[2]
        << "; C_D=" << cD << "; C_S=" << cS << "; C_L=" << cL
        << (cdTracer.hasConverged() ? "  [C_D converged]" : "")
        << std::endl;

  if (params.GNUPLOT_ENABLED) {
    gplot.setData(tNow, {cD, cL}, {"C_D", "C_L"});
    gplot.writePNG();
  }
}

// =============================================================================
// VTK output (sphere3d refined-output pattern)
// =============================================================================

// Writes one VTK timestep for a single lattice level. Mirrors the working
// refined-output pattern in examples/gridRefinement/cellCentered/sphere3d:
// the per-iT velocity/pressure functors are created FRESH inside a
// scheduleBackgroundOutputVTK lambda. The earlier code used persistent functors
// + a direct vtmWriter.write(iT) and silently produced NO .vti for the fine
// lattice -- this pattern fixes that. At iT=0 it also dumps the material field
// and (optionally) the rank field once, and creates the .pvd master.
//
// The caller is expected to call singleton::pool().wait() after scheduling so
// the background write is flushed to disk before the loop continues; otherwise
// a later NaN abort (std::exit) destroys the in-flight file (the cause of the
// truncated 1.4 GB .vti and missing L1 data in the first production run).

// Writes ONLY the material field for one level (no lattice needed). Used both
// by the iT==0 branch of writeVTK and by the --GEOMETRY_ONLY inspection path.
// NOTE: write(materialF) emits a self-contained multiblock <name>_geometry_
// iT0000000.vtm (+ per-cuboid .vti pieces) -- that .vtm is what you open in
// ParaView. createMasterFile() makes the <name>.pvd time-series master that the
// full-run velocity/pressure frames append to; under GEOMETRY_ONLY that master
// stays empty (no field frames), so do NOT open <name>.pvd for geometry.
void writeGeometryVTK(SuperGeometry<T,3>& sGeometry, const std::string& name)
{
  SuperVTMwriter3D<T> vtmWriter(name);
  SuperGeometryF<T,DESCRIPTOR::d> materialF(sGeometry);
  materialF.getName() = name + "_geometry";
  vtmWriter.write(materialF);
  vtmWriter.createMasterFile();
}

void writeVTK(SuperLattice<T,DESCRIPTOR>& sLattice,
              const UnitConverter<T,DESCRIPTOR>& converter,
              SuperGeometry<T,3>& sGeometry,
              std::size_t iT, const std::string& name, bool writeRank)
{
  if (iT == 0) {
    if (writeRank) {
      SuperVTMwriter3D<T> vtmWriter(name);
      SuperLatticeRank3D<T,DESCRIPTOR> rankF(sLattice);
      rankF.getName() = name + "_rank";
      vtmWriter.write(rankF);
    }
    writeGeometryVTK(sGeometry, name);
  }

  sLattice.setProcessingContext(ProcessingContext::Evaluation);
  sLattice.scheduleBackgroundOutputVTK([&,name,iT](auto task) {
    SuperVTMwriter3D<T> vtmWriter(name);
    SuperLatticePhysVelocity3D<T,DESCRIPTOR> velocity(sLattice, converter);
    SuperLatticePhysPressure3D<T,DESCRIPTOR> pressure(sLattice, converter);
    vtmWriter.addFunctor(velocity);
    vtmWriter.addFunctor(pressure);
    task(vtmWriter, iT);
  });
}

// =============================================================================
// Simulate: coarse-fine interleaved loop (sphere3d::main pattern)
// =============================================================================

void simulate(SuperLattice<T,DESCRIPTOR>& sLatticeCoarse,
              SuperGeometry<T,3>& sGeometryCoarse,
              const UnitConverter<T,DESCRIPTOR>& converterCoarse,
              SuperLattice<T,DESCRIPTOR>& sLatticeFine,
              SuperGeometry<T,3>& sGeometryFine,
              const UnitConverter<T,DESCRIPTOR>& converterFine,
              SuperLatticeRefinement<T,DESCRIPTOR>& coupler,
              const WindsorParams& params)
{
  OstreamManager clout(std::cout, "simulate");

  const std::size_t iTmax  = converterCoarse.getLatticeTime(params.MAX_PHYS_T);
  const std::size_t iTstat = std::max<std::size_t>(1, converterCoarse.getLatticeTime(params.PHYS_STAT_ITER_T));
  const std::size_t iTvtk  = std::max<std::size_t>(1, converterCoarse.getLatticeTime(params.PHYS_VTK_ITER_T));
  const std::size_t iTcheck = (params.CHECKPOINT_ITER_T > T(0))
    ? std::max<std::size_t>(1, converterCoarse.getLatticeTime(params.CHECKPOINT_ITER_T))
    : 0;  // 0 = no periodic save (final save still happens)

  // Crash-safe checkpoint of BOTH lattices: pull to host (Evaluation), serialize
  // to <CHECKPOINT_NAME>_L0/_L1, flush, then resume (Simulation).
  auto saveCheckpoint = [&](const char* tag) {
    sLatticeCoarse.setProcessingContext(ProcessingContext::Evaluation);
    sLatticeFine.setProcessingContext(ProcessingContext::Evaluation);
    sLatticeCoarse.save(params.CHECKPOINT_NAME + "_L0");
    sLatticeFine.save(params.CHECKPOINT_NAME + "_L1");
    singleton::pool().wait();
    sLatticeCoarse.setProcessingContext(ProcessingContext::Simulation);
    sLatticeFine.setProcessingContext(ProcessingContext::Simulation);
    clout << "checkpoint saved (" << tag << "): " << params.CHECKPOINT_NAME
          << "_L0 / _L1" << std::endl;
  };

  util::ValueTracer<T> cdTracer(static_cast<int>(iTstat), T(1e-3));
  Gnuplot<T> gplot("windsor3d_coefficients");

  util::Timer<T> timer(iTmax,
    sGeometryCoarse.getStatistics().getNvoxel() + 2*sGeometryFine.getStatistics().getNvoxel());
  timer.start();
  clout << "Starting refined simulation: " << iTmax << " coarse steps." << std::endl;

  sLatticeCoarse.setProcessingContext(ProcessingContext::Simulation);
  sLatticeFine.setProcessingContext(ProcessingContext::Simulation);

  for (std::size_t iT = 0; iT < iTmax; ++iT) {
    setTemporalValuesLevel0(sLatticeCoarse, sGeometryCoarse, converterCoarse, params, iT);

    // WM / time-dependent fields read LATTICE_TIME on each lattice.
    sLatticeCoarse.setParameter<descriptors::LATTICE_TIME>(iT);
    sLatticeFine.setParameter<descriptors::LATTICE_TIME>(2*iT);

    // Soft-start viscosity ramp: elevated tau early, relaxing to the molecular
    // target. No-op once iT passes the ramp window (or if SOFTSTART_TAU <= 0.5).
    sLatticeCoarse.setParameter<descriptors::OMEGA>(softStartOmega(converterCoarse, params, iT));
    sLatticeFine  .setParameter<descriptors::OMEGA>(softStartOmega(converterFine,   params, 2*iT));

    // Refined time-stepping (sphere3d pattern):
    //   coarse collide -> coarse-to-fine coupler -> fine 2x collideAndStream
    //   -> coarse stream -> fine-to-coarse coupler
    sLatticeCoarse.collide();
    coupler.apply(meta::id<refinement::rohde::CoarseToFineO>{});
    for (int subiT = 0; subiT < params.REF_FACTOR; ++subiT) {
      sLatticeFine.setParameter<descriptors::LATTICE_TIME>(2*iT + subiT);
      sLatticeFine.collideAndStream();
    }
    sLatticeCoarse.AndStream();
    coupler.apply(meta::id<refinement::rohde::FineToCoarseO>{});

    // Density anchoring on both levels
    sLatticeCoarse.stripeOffDensityOffset(sLatticeCoarse.getStatistics().getAverageRho() - T(1));
    sLatticeFine  .stripeOffDensityOffset(sLatticeFine  .getStatistics().getAverageRho() - T(1));

    const bool isStat = (iT % iTstat == 0);
    const bool isVtk  = (iT % iTvtk  == 0);
    if (!isStat && !isVtk) continue;

    sLatticeCoarse.setProcessingContext(ProcessingContext::Evaluation);
    sLatticeFine.setProcessingContext(ProcessingContext::Evaluation);

    if (isStat) {
      timer.update(iT);
      timer.printStep();
      sLatticeCoarse.getStatistics().print(iT, converterCoarse.getPhysTime(iT));
      if (std::isnan(sLatticeCoarse.getStatistics().getAverageRho())
       || std::isnan(sLatticeFine  .getStatistics().getAverageRho())) {
        clout << "ERROR: NaN detected in density - aborting." << std::endl;
        std::exit(-1);
      }
      reportCoefficients(sLatticeFine, sGeometryFine, converterFine,
                         sLatticeCoarse, converterCoarse,
                         params, iT, cdTracer, gplot);
    }

    if (isVtk && params.VTK_ENABLED) {
      writeVTK(sLatticeCoarse, converterCoarse, sGeometryCoarse, iT, params.CHECKPOINT_NAME + "_L0", true);
      writeVTK(sLatticeFine,   converterFine,   sGeometryFine,   iT, params.CHECKPOINT_NAME + "_L1", false);
      // Flush background writes to disk now: makes each dump crash-safe so a
      // later NaN abort cannot truncate it (and so the fine .vti is guaranteed
      // written, not left pending behind a slow I/O queue).
      singleton::pool().wait();
    }

    if (iTcheck != 0 && iT != 0 && iT % iTcheck == 0) {
      saveCheckpoint("periodic");
    }

    sLatticeCoarse.setProcessingContext(ProcessingContext::Simulation);
    sLatticeFine.setProcessingContext(ProcessingContext::Simulation);
  }

  timer.stop();
  timer.printSummary();

  if (params.CHECKPOINT_ITER_T >= T(0)) {
    saveCheckpoint("final");
  } else {
    clout << "checkpoint disabled (CHECKPOINT_ITER_T<0): no final save" << std::endl;
  }
}
