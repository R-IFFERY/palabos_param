
/** \file
 * Coupling between grids of different refinement level -- implementation.
 */

#include "gridRefinement/couplingInterfaceGenerator2D.h"

#include <map>
#include <vector>

#include "core/globalDefs.h"
#include "gridRefinement/boxLogic2D.hh"
#include "gridRefinement/couplingInterfaceGenerator2D.hh"
#include "gridRefinement/gridRefinementFunctional2D.h"
#include "gridRefinement/gridRefinementFunctional2D.hh"
#include "gridRefinement/quadtreeGridStructure.h"
#include "gridRefinement/rescaleEngine.h"
#include "io/imageWriter.h"
#include "offLattice/triangleSet.hh"
#include "offLattice/triangleSetGenerator.hh"

namespace plb {

[[maybe_unused]] CouplingInterfaces2D::CouplingInterfaces2D(
    QuadtreeGridStructure const &qgs_, int level_, int overlapWidth) :
    qgs(qgs_), level(level_)
{
    bool includeOverlaps = false;
    std::vector<plint> blockIdsPerLevel = qgs.getBlockIdsAtLevel(level, includeOverlaps);

    Box2D bulk;
    plint levelTmp = 0;
    plint processId = 0;
    // TriangleSet<double> *triangleSet = 0;
    // Array<plint,3> nSegments = Array<plint,3>(1, 1, 1);

    // triangleSet = new TriangleSet<double>(DBL);
    for (long iA : blockIdsPerLevel) {
        qgs.getBlock(iA, bulk, levelTmp, processId);

        const Array<bool, 8> neighbors = boxLogic2D::getNeighbors(qgs, iA);

        const Array<bool, 8> bcNeighbors = boxLogic2D::getBcNeighbors(qgs, iA);

        const Array<bool, 8> allocatedNeighbors = boxLogic2D::getAllocatedNeighbors(qgs, iA);

        boxLogic2D::getInterfaces(
            bulk, neighbors, bcNeighbors, allocatedNeighbors, overlapWidth,
            coarseToFineEdgesFineUnits, coarseToFineEdgesCoarseUnits,
            coarseToFineCornersCoarseUnits, coarseToFineEdgesCoarseUnitsExtended,
            fineToCoarseEdgesFineUnits, fineToCoarseEdgesCoarseUnits,
            coarseToFineBoundaryCornersCoarseUnits, fineToCoarseBoundaryCornersCoarseUnits);
    }

    coarseToFineEdgesFineUnits = boxLogic2D::merge(coarseToFineEdgesFineUnits);
    coarseToFineEdgesCoarseUnits = boxLogic2D::merge(coarseToFineEdgesCoarseUnits);
    // coarseToFineCornersCoarseUnits         = boxLogic2D::merge(coarseToFineCornersCoarseUnits);
    coarseToFineEdgesCoarseUnitsExtended = boxLogic2D::merge(coarseToFineEdgesCoarseUnitsExtended);
    fineToCoarseEdgesFineUnits = boxLogic2D::merge(fineToCoarseEdgesFineUnits);
    fineToCoarseEdgesCoarseUnits = boxLogic2D::merge(fineToCoarseEdgesCoarseUnits);

    coarseToFineBoundaryCornersCoarseUnits =
        boxLogic2D::merge(coarseToFineBoundaryCornersCoarseUnits);
    fineToCoarseBoundaryCornersCoarseUnits =
        boxLogic2D::merge(fineToCoarseBoundaryCornersCoarseUnits);
}

[[maybe_unused]] void CouplingInterfaces2D::writeInterfaces(
    double dx, const Array<double, 2> &pos) const
{
    Array<double, 3> pos3;
    pos3[0] = pos[0];
    pos3[1] = pos[1];
    pos3[2] = 0;
    auto triangleSet = new TriangleSet<double>(DBL);

    Box2D bulk;
    plint levelTmp = 0;
    plint processId = 0;

    bool includeOverlaps = false;
    std::vector<plint> blockIdsPerLevel = qgs.getBlockIdsAtLevel(level, includeOverlaps);
    for (long iA : blockIdsPerLevel) {
        qgs.getBlock(iA, bulk, levelTmp, processId);
        Box2D btmp = bulk.multiply(util::intTwoToThePower((int)qgs.getNumLevels() - level - 1));
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((double)lx, (double)ly, 2, 2);
        triangleSet->append(rectSet);
    }
    std::string fname =
        createFileName(global::directories().getOutputDir() + "bulk", level, 2) + ".stl";
    // pcout << fname << std::endl;
    triangleSet->scale(dx);
    triangleSet->translate(pos3);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;

    // pcout << "writing int" << level << std::endl;
    triangleSet = new TriangleSet<double>(DBL);

    for (const auto &coarseToFineEdgesFineUnit : coarseToFineEdgesFineUnits) {
        Box2D btmp = coarseToFineEdgesFineUnit.bb.multiply(
            util::intTwoToThePower((int)qgs.getNumLevels() - level - 1));
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((double)lx, (double)ly, 2, 2);
        triangleSet->append(rectSet);
    }
    fname = createFileName(
                global::directories().getOutputDir() + "coarseToFinePlanesFineUnits", level, 2)
            + ".stl";
    // pcout << fname << std::endl;
    triangleSet->scale(dx);
    triangleSet->translate(pos3);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;

    triangleSet = new TriangleSet<double>(DBL);
    for (const auto &coarseToFineEdgesCoarseUnit : coarseToFineEdgesCoarseUnits) {
        Array<plint, 2> nCells;
        nCells.resetToZero();
        nCells[0] = (coarseToFineEdgesCoarseUnit.orientation == -1) ? 1 : 0;
        nCells[1] = (coarseToFineEdgesCoarseUnit.orientation == +1) ? 1 : 0;
        Box2D btmp = coarseToFineEdgesCoarseUnit.bb
                         .multiply(util::intTwoToThePower((int)qgs.getNumLevels() - level))
                         .enlarge(nCells, coarseToFineEdgesCoarseUnit.direction);
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((double)lx, (double)ly, 2, 2);
        triangleSet->append(rectSet);
    }
    fname = createFileName(
                global::directories().getOutputDir() + "coarseToFinePlanesCoarseUnits", level, 2)
            + ".stl";
    triangleSet->scale(dx);
    triangleSet->translate(pos3);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;

    triangleSet = new TriangleSet<double>(DBL);
    for (const auto &iA : coarseToFineEdgesCoarseUnitsExtended) {
        Box2D btmp = iA.bb.multiply(util::intTwoToThePower((int)qgs.getNumLevels() - level));
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((int)lx, (int)ly, 2, 2);
        triangleSet->append(rectSet);
    }
    fname = createFileName(
                global::directories().getOutputDir() + "coarseToFinePlanesCoarseUnitsExtended",
                level, 2)
            + ".stl";
    triangleSet->scale(dx);
    triangleSet->translate(pos3);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;

    triangleSet = new TriangleSet<double>(DBL);
    for (const auto &fineToCoarseEdgesFineUnit : fineToCoarseEdgesFineUnits) {
        Box2D btmp = fineToCoarseEdgesFineUnit.multiply(
            util::intTwoToThePower((int)qgs.getNumLevels() - level - 1));
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((double)lx, (double)ly, 2, 2);
        triangleSet->append(rectSet);
    }
    fname = createFileName(
                global::directories().getOutputDir() + "fineToCoarsePlanesFineUnits", level, 2)
            + ".stl";
    triangleSet->scale(dx);
    triangleSet->translate(pos3);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;

    triangleSet = new TriangleSet<double>(DBL);
    for (const auto &fineToCoarseEdgesCoarseUnit : fineToCoarseEdgesCoarseUnits) {
        Box2D btmp = fineToCoarseEdgesCoarseUnit.bb.multiply(
            util::intTwoToThePower((int)qgs.getNumLevels() - level));
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((double)lx, (double)ly, 2, 2);
        triangleSet->append(rectSet);
    }
    fname = createFileName(
                global::directories().getOutputDir() + "fineToCoarsePlanesCoarseUnits", level, 2)
            + ".stl";
    triangleSet->scale(dx);
    triangleSet->translate(pos3);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;

    // pcout << dx << " " << pos3[0] << ", " << pos3[1] << ", " << pos3[2] << std::endl;

    triangleSet = new TriangleSet<double>(DBL);
    for (plint iA = 0; iA < (plint)coarseToFineCornersCoarseUnits.size(); ++iA) {
        Array<plint, 4> ary;
        ary.resetToZero();
        plint planeDir = coarseToFineCornersCoarseUnits[iA].edgeDir;
        plint dir1 = coarseToFineCornersCoarseUnits[iA].dir1;

        if (planeDir == 0) {
            if (dir1 == 1) {
                ary[3] = -1;
            } else if (dir1 == -1) {
                ary[2] = 1;
            }
        } else if (planeDir == 1) {
            if (dir1 == 1) {
                ary[1] = -1;
            } else if (dir1 == -1) {
                ary[0] = 1;
            }
        }
        Box2D btmp = coarseToFineEdgesCoarseUnits[iA]
                         .bb.multiply(util::intTwoToThePower((int)qgs.getNumLevels() - level))
                         .enlarge(ary);
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((double)lx, (double)ly, 2, 2);
        triangleSet->append(rectSet);
    }
    fname = createFileName(
                global::directories().getOutputDir() + "coarseToFineEdgesCoarseUnits", level, 2)
            + ".stl";
    triangleSet->scale(dx);
    triangleSet->translate(pos3);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;

    triangleSet = new TriangleSet<double>(DBL);
    for (const auto &coarseToFineBoundaryCornersCoarseUnit : coarseToFineBoundaryCornersCoarseUnits)
    {
        Array<plint, 4> ary;
        ary.resetToZero();
        plint planeDir = coarseToFineBoundaryCornersCoarseUnit.edgeDir;
        plint dir1 = coarseToFineBoundaryCornersCoarseUnit.dir1;

        if (planeDir == 0) {
            if (dir1 == 1) {
                ary[3] = -1;
            } else if (dir1 == -1) {
                ary[2] = 1;
            }
        } else if (planeDir == 1) {
            if (dir1 == 1) {
                ary[1] = -1;
            } else if (dir1 == -1) {
                ary[0] = 1;
            }
        }
        Box2D btmp = coarseToFineBoundaryCornersCoarseUnit.bb
                         .multiply(util::intTwoToThePower((int)qgs.getNumLevels() - level))
                         .enlarge(Array<plint, 4>(0, 1, 0, 1));
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((double)lx, (double)ly, 2, 2);
        triangleSet->append(rectSet);
    }

    fname =
        createFileName(
            global::directories().getOutputDir() + "coarseToFineBoundaryEdgesCoarseUnits", level, 2)
        + ".stl";
    triangleSet->scale(dx);
    triangleSet->translate(pos3);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;

    triangleSet = new TriangleSet<double>(DBL);
    for (const auto &fineToCoarseBoundaryCornersCoarseUnit : fineToCoarseBoundaryCornersCoarseUnits)
    {
        Box2D btmp = fineToCoarseBoundaryCornersCoarseUnit.bb
                         .multiply(util::intTwoToThePower((int)qgs.getNumLevels() - level))
                         .enlarge(Array<plint, 4>(0, 1, 0, 1));
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((double)lx, (double)ly, 2, 2);
        triangleSet->append(rectSet);
    }

    fname =
        createFileName(
            global::directories().getOutputDir() + "fineToCoarseBoundaryEdgesCoarseUnits", level, 2)
        + ".stl";
    triangleSet->scale(dx);
    triangleSet->translate(pos3);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;
}

}  // namespace plb
