/*  Lattice Boltzmann sample, written in C++, using the OpenLB library.
 *
 *  Windsor squareback at AutoCFD5 Case 1 conditions, with cell-centred grid
 *  refinement around the body and wake.
 *
 *  Driver pattern is sampled from
 *    examples/gridRefinement/cellCentered/sphere3d/sphere3d.cpp
 */

#include "windsor3d.h"

int main(int argc, char* argv[])
{
  initialize(&argc, &argv);
  OstreamManager clout(std::cout, "main");

  // === Parameters ===
  WindsorParams params;
  params.readCLI(argc, argv);
  params.print();

  // === Level 0 unit converter ===
  // CHANGE 1: charPhysLength = L_VEHICLE = 1.044 m and the physViscosity is
  //    nu = PHYS_CHAR_VELOCITY * L_VEHICLE / REYNOLDS
  //      = 40 * 1.044 / 2.9e6 = 1.44e-5 m^2/s   (real air)
  // so Re = 2.9e6 is EXACT on the vehicle length. dx = L_VEHICLE / RESOLUTION.
  const UnitConverterFromResolutionAndLatticeVelocity<T,DESCRIPTOR> converterL0(
    params.RESOLUTION,
    params.LATTICE_CHAR_VELOCITY,
    params.L_VEHICLE,
    params.PHYS_CHAR_VELOCITY,
    params.PHYS_CHAR_VELOCITY * params.L_VEHICLE / params.REYNOLDS,  // physViscosity
    params.PHYS_CHAR_DENSITY
  );
  converterL0.print();

  // === Cuboid decomposition for level 0 ===
  Vector<T,3> domainOrigin{T(windsor::xMin), T(-windsor::width/2), T(0)};
  Vector<T,3> domainExtent{T(windsor::xMax - windsor::xMin), T(windsor::width), T(windsor::height)};
  IndicatorCuboid3D<T> domainI(domainExtent, domainOrigin);

  // Start with a single cuboid, then splitFractional into pieces that align
  // with the refinement box. CuboidDecomposition::splitFractional appends the
  // new pieces to the END of the cuboid list and then erases the parent --
  // so each subsequent split has to target the new index of the surviving
  // refinement piece, NOT the index the parent occupied before.
  //
  // Splits compute fractions from the actual domain and refinement-box extents,
  // so dx changing with RESOLUTION (CHANGE 1) does NOT affect these fractions.
  const T domLenX = T(windsor::xMax - windsor::xMin);                          // 11.00 m
  const T domLenY = T(windsor::width);                                          //  1.92 m
  const T domLenZ = T(windsor::height);                                         //  1.32 m
  const T preX  = (T(params.REF_X_MIN) - T(windsor::xMin)) / domLenX;
  const T refX  = (T(params.REF_X_MAX - params.REF_X_MIN)) / domLenX;
  const T postX = T(1) - preX - refX;
  const T preY  = (T(params.REF_Y_MIN) - T(-windsor::width/2)) / domLenY;
  const T refY  = (T(params.REF_Y_MAX - params.REF_Y_MIN)) / domLenY;
  const T postY = T(1) - preY - refY;
  const T preZ  = T(params.REF_Z_MIN) / domLenZ;
  const T refZ  = T(params.REF_Z_MAX - params.REF_Z_MIN) / domLenZ;
  const T postZ = T(1) - preZ - refZ;

  CuboidDecomposition3D<T> cDecompL0(domainI, converterL0.getPhysDeltaX());

  // x-split of iC=0 (whole domain):
  //   parent erased; new pieces appended -> [preX(0), refX(1), postX(2)]
  cDecompL0.splitFractional(0, 0, {preX, refX, postX});
  // y-split of iC=1 (refX slab):
  //   appended pre/ref/post-Y to the end, then erased iC=1 ->
  //   [preX(0), postX(1), preY(2), refY(3), postY(4)]
  cDecompL0.splitFractional(1, 1, {preY, refY, postY});
  // z-split of iC=3 (refY block, the future refinement box at full Z):
  //   appended ref/post-Z to the end, then erased iC=3 ->
  //   [preX(0), postX(1), preY(2), postY(3), refZ(4), postZ(5)]
  cDecompL0.splitFractional(3, 2, {refZ, postZ});
  constexpr int iRefBox = 4;  // refinement-box cuboid (refX, refY, refZ slab)

  // Sanity-check the refinement-box index. If OpenLB's splitFractional
  // semantics ever change, this catches the regression at startup rather
  // than producing a silently broken L1 that NaNs ~800 steps in.
  {
    OstreamManager clout(std::cout, "main");
    const auto origin = cDecompL0.get(iRefBox).getOrigin();
    const T dx = converterL0.getPhysDeltaX();
    if (util::fabs(origin[0] - T(params.REF_X_MIN)) > dx ||
        util::fabs(origin[1] - T(params.REF_Y_MIN)) > dx ||
        util::fabs(origin[2] - T(params.REF_Z_MIN)) > dx) {
      clout << "ERROR: refinement-box cuboid not at expected iC=" << iRefBox
            << ". origin=(" << origin[0] << "," << origin[1] << "," << origin[2]
            << ") expected~(" << params.REF_X_MIN << "," << params.REF_Y_MIN
            << "," << params.REF_Z_MIN << ")" << std::endl;
      std::exit(1);
    }
  }

  // === Build level 1 cuboid decomposition: keep only the refinement-box
  //     cuboid, then refine by REF_FACTOR. ===
  //
  // CuboidDecomposition::remove(IndicatorF) keeps any cuboid with even ONE
  // cell inside the indicator. The refinement-box corner snaps to L0 voxels,
  // so the post-X slab shares a one-cell-wide x-edge with the refinement-box
  // indicator and would survive remove(refI), pulling the entire downstream
  // tunnel (and the outlet wall) into L1 without any BC there. Remove by
  // explicit index instead -- iterate from highest to lowest so the indices
  // stay valid as we erase.
  auto cDecompL1 = cDecompL0;
  for (int iC = static_cast<int>(cDecompL1.size()) - 1; iC >= 0; --iC) {
    if (iC != iRefBox) {
      cDecompL1.remove(iC);
    }
  }
  cDecompL1.refine(params.REF_FACTOR);
  clout << "L1 cuboid decomposition after remove+refine:" << std::endl;
  cDecompL1.print();

  // Adjust load-balancer weights so refined cells contribute proportionally.
  for (int iC = 0; iC < cDecompL0.size(); ++iC) {
    auto& cuboid = cDecompL0.get(iC);
    cuboid.setWeight(cuboid.getLatticeVolume());
    auto origin = cDecompL0.get(iC).getOrigin();
    for (int jC = 0; jC < cDecompL1.size(); ++jC) {
      if (cDecompL1.get(jC).getOrigin() == origin) {
        cuboid.setWeight(cuboid.getWeight() +
          params.REF_FACTOR * cDecompL1.get(jC).getLatticeVolume());
      }
    }
  }

  HeuristicLoadBalancer<T> loadBalancerL0(cDecompL0);
  SuperGeometry<T,3> sGeometryL0(cDecompL0, loadBalancerL0, params.OVERLAP);

  // === STL readers (shared between L0 and L1) ===
  STLreader<T> bodyReader("Windsor_Square_nW.stl", converterL0.getPhysDeltaX(), T(1));
  STLreader<T> pinsReader("Windsor_Pins.stl",      converterL0.getPhysDeltaX(), T(1));

  prepareGeometryLevel0(converterL0, sGeometryL0, bodyReader, pinsReader, params);

  // === Level 1 geometry =====================================================
  // Built BEFORE any lattice so --GEOMETRY_ONLY can dump both levels' material
  // fields without allocating a SuperLattice.
  RefinedLoadBalancer<T,3> loadBalancerL1(cDecompL0, loadBalancerL0, cDecompL1);
  auto converterL1 = convectivelyRefineUnitConverter(converterL0, params.REF_FACTOR);
  converterL1.print();

  SuperGeometry<T,3> sGeometryL1(cDecompL1, loadBalancerL1, params.OVERLAP);
  // L1 needs its own STL readers because the voxel size differs from L0.
  STLreader<T> bodyReaderL1("Windsor_Square_nW.stl", converterL1.getPhysDeltaX(), T(1));
  STLreader<T> pinsReaderL1("Windsor_Pins.stl",      converterL1.getPhysDeltaX(), T(1));
  prepareGeometryLevel1(converterL1, sGeometryL1, bodyReaderL1, pinsReaderL1, params);

  // === Geometry-only inspection path =======================================
  // Build both SuperGeometries, dump the material field for each level, and
  // exit BEFORE allocating any lattice. Light enough to run locally at
  // production RESOLUTION (no collide, no time loop). Inspect in ParaView.
  if (params.GEOMETRY_ONLY) {
    clout << "GEOMETRY_ONLY: writing material VTK for both levels and exiting."
          << std::endl;
    writeGeometryVTK(sGeometryL0, params.CHECKPOINT_NAME + "_L0");
    writeGeometryVTK(sGeometryL1, params.CHECKPOINT_NAME + "_L1");
    singleton::pool().wait();
    return 0;
  }

  // === Lattices =============================================================
  SuperLattice<T,DESCRIPTOR> sLatticeL0(converterL0, cDecompL0, loadBalancerL0, params.OVERLAP);
  prepareLatticeLevel0(sLatticeL0, converterL0, sGeometryL0, params);

  SuperLattice<T,DESCRIPTOR> sLatticeL1(converterL1, cDecompL1, loadBalancerL1, params.OVERLAP);
  prepareLatticeLevel1(sLatticeL1, converterL1, sGeometryL1, params);

  // === Coupler ===
  auto refinementCoupler = refinement::rohde::makeCoupler(
    sLatticeL0, sGeometryL0,
    sLatticeL1, sGeometryL1,
    sGeometryL1.getMaterialIndicator(1));

  // === Initial values ===
  // Always run the quiet-start setup first (defines POROSITY/FORCE fields and
  // calls initialize() -- the structural setup the lattice needs). Then, if a
  // checkpoint was requested, overwrite the cell state with it. This mirrors the
  // examples/particles/bifurcation3d pattern (initialize -> load).
  setInitialValuesLevel0(sLatticeL0, sGeometryL0);
  setInitialValuesLevel1(sLatticeL1, sGeometryL1);

  if (!params.LOAD_CHECKPOINT.empty()) {
    const bool ok0 = sLatticeL0.load(params.LOAD_CHECKPOINT + "_L0");
    const bool ok1 = sLatticeL1.load(params.LOAD_CHECKPOINT + "_L1");
    if (!ok0 || !ok1) {
      clout << "ERROR: checkpoint '" << params.LOAD_CHECKPOINT
            << "' not loadable (L0=" << ok0 << " L1=" << ok1
            << "). Refusing to silently cold-start a ramp stage." << std::endl;
      return 1;
    }
    sLatticeL0.setProcessingContext(ProcessingContext::Simulation);
    sLatticeL1.setProcessingContext(ProcessingContext::Simulation);
    clout << "Loaded checkpoint '" << params.LOAD_CHECKPOINT
          << "' on both levels (cold start skipped)." << std::endl;
  }

  // === Simulate ===
  simulate(sLatticeL0, sGeometryL0, converterL0,
           sLatticeL1, sGeometryL1, converterL1,
           *refinementCoupler,
           params);

  singleton::pool().wait();
  return 0;
}
