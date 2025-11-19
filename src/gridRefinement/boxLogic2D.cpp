
#include "gridRefinement/boxLogic2D.h"

#include <string>
#include <vector>

#include "core/array.h"
#include "core/geometry2D.h"
#include "core/globalDefs.h"
#include "gridRefinement/boxLogic2D.hh"
#include "offLattice/triangleSet.h"
#include "offLattice/triangleSet.hh"

#include "offLattice/triangleSetGenerator.hh"

namespace plb::boxLogic2D {

typedef QuadtreeTables QT;

bool merge(Edge &e1, Edge const &e2)
{
    return merge(e1.bb, e2.bb);
}

bool merge(Corner &c1, Corner const &c2)
{
    return merge(c1.bb, c2.bb);
}

bool merge(DirectedEdge &p1, DirectedEdge const &p2)
{
    if ((p1.direction == p2.direction) && (p1.orientation == p2.orientation)) {
        return merge(p1.bb, p2.bb);
    }
    return false;
}

bool merge(DirectedCorner &c1, DirectedCorner const &c2)
{
    if ((c1.edgeDir == c2.edgeDir) && (c1.dir1 == c2.dir1)) {
        return merge(c1.bb, c2.bb);
    }
    return false;
}

bool operator<(std::pair<plint, Box2D> const &box1, std::pair<plint, Box2D> const &box2)
{
    return (box1.second < box2.second);
}

// returns the corners of a box (excluding the corner points)
[[maybe_unused]] std::vector<Corner> getCorners(const Box2D &box)
{
    std::vector<Corner> corners;

    corners.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y0));
    corners.emplace_back(Box2D(box.x0, box.x0, box.y1, box.y1));
    corners.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y0));
    corners.emplace_back(Box2D(box.x1, box.x1, box.y1, box.y1));

    PLB_ASSERT(containsNoDuplicates(corners, false) && "Corners must be unique.")
    PLB_ASSERT(corners.size() == 4 && "There are 4 corners in a box.")

    return corners;
}

[[maybe_unused]] bool thicknessOne(std::vector<Box2D> &b)
{
    for (auto &it : b) {
        bool one = ((it.x0 == it.x1) || (it.y0 == it.y1));
        if (one) {
            return true;
        }
    }
    return false;
}

[[maybe_unused]] std::vector<Box2D> removeOverlapsOfBoxes(const std::vector<Box2D> &origBoxes)
{
    std::vector<Box2D> result;

    result = origBoxes;
    plint iA = 0;
    bool allIntRemoved = false;

    while (!allIntRemoved && !origBoxes.empty()) {
        // pcout << "before = " << iA << ", " << result.size() << std::endl;

        std::vector<Box2D> newBoxes;
        newBoxes.insert(newBoxes.begin(), result.begin(), result.begin() + iA + 1);
        for (plint iB = iA + 1; iB < (plint)result.size(); ++iB) {
            std::vector<Box2D> resultTmp;
            except(result[iB], result[iA], resultTmp);
            // if (thicknessOne(resultTmp)) {
            // resultTmp.clear();
            // except(result[iA], result[iB], resultTmp);
            // }
            newBoxes.insert(newBoxes.end(), resultTmp.begin(), resultTmp.end());
        }
        result = newBoxes;
        ++iA;
        // pcout << "after = " << iA << ", " << result.size() << std::endl;
        if ((plint)result.size() == iA) {
            allIntRemoved = true;
        }
    }
    return result;
}

std::vector<DirectedEdge> getDirectedEdges(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor)
{
    std::vector<DirectedEdge> edges;

    // x edges (must be 2 of them)
    if ((!neighbor[QT::edge0N()] && allocNeighbor[QT::edge0N()]) && !bcNeighbor[QT::edge0N()]) {
        edges.emplace_back(Box2D(box.x0, box.x0, box.y0 + 1, box.y1 - 1), 0, -1);
    }
    if ((!neighbor[QT::edge0P()] && allocNeighbor[QT::edge0P()]) && !bcNeighbor[QT::edge0P()]) {
        edges.emplace_back(Box2D(box.x1, box.x1, box.y0 + 1, box.y1 - 1), 0, +1);
    }

    // y edges (must be 2 of them)
    if ((!neighbor[QT::edge1N()] && allocNeighbor[QT::edge1N()]) && !bcNeighbor[QT::edge1N()]) {
        edges.emplace_back(Box2D(box.x0 + 1, box.x1 - 1, box.y0, box.y0), 1, -1);
    }
    if ((!neighbor[QT::edge1P()] && allocNeighbor[QT::edge1P()]) && !bcNeighbor[QT::edge1P()]) {
        edges.emplace_back(Box2D(box.x0 + 1, box.x1 - 1, box.y1, box.y1), 1, +1);
    }

    return edges;
}

std::vector<DirectedEdge> getCompleteDirectedEdges(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor)
{
    std::vector<DirectedEdge> edges;

    // x planes (must be 2 of them)
    if ((!neighbor[QT::edge0N()] && allocNeighbor[QT::edge0N()]) && !bcNeighbor[QT::edge0N()]) {
        edges.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y1), 0, -1);
    }

    if ((!neighbor[QT::edge0P()] && allocNeighbor[QT::edge0P()]) && !bcNeighbor[QT::edge0P()]) {
        edges.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y1), 0, +1);
    }

    if ((!neighbor[QT::edge1N()] && allocNeighbor[QT::edge1N()]) && !bcNeighbor[QT::edge1N()]) {
        edges.emplace_back(Box2D(box.x0, box.x1, box.y0, box.y0), 1, -1);
    }

    if ((!neighbor[QT::edge1P()] && allocNeighbor[QT::edge1P()]) && !bcNeighbor[QT::edge1P()]) {
        edges.emplace_back(Box2D(box.x0, box.x1, box.y1, box.y1), 1, +1);
    }
    return edges;
}

std::vector<DirectedCorner> getDirectedCorners(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor)
{
    std::vector<DirectedCorner> corners;

    if ((!neighbor[QT::edge0N()] && allocNeighbor[QT::edge0N()])
        && (!neighbor[QT::edge1N()] && allocNeighbor[QT::edge1N()]) && !bcNeighbor[QT::edge0N()]
        && !bcNeighbor[QT::edge1N()])
    {
        corners.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y0), 0, -1);
        corners.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y0), 1, -1);
    }

    if ((!neighbor[QT::edge0N()] && allocNeighbor[QT::edge0N()])
        && (!neighbor[QT::edge1P()] && allocNeighbor[QT::edge1P()]) && !bcNeighbor[QT::edge0N()]
        && !bcNeighbor[QT::edge1P()])
    {
        corners.emplace_back(Box2D(box.x0, box.x0, box.y1, box.y1), 0, +1);
        corners.emplace_back(Box2D(box.x0, box.x0, box.y1, box.y1), 1, -1);
    }

    if ((!neighbor[QT::edge0P()] && allocNeighbor[QT::edge0P()])
        && (!neighbor[QT::edge1N()] && allocNeighbor[QT::edge1N()]) && !bcNeighbor[QT::edge0P()]
        && !bcNeighbor[QT::edge1N()])
    {
        corners.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y0), 0, -1);
        corners.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y0), 1, +1);
    }

    if ((!neighbor[QT::edge0P()] && allocNeighbor[QT::edge0P()])
        && (!neighbor[QT::edge1P()] && allocNeighbor[QT::edge1P()]) && !bcNeighbor[QT::edge0P()]
        && !bcNeighbor[QT::edge1P()])
    {
        corners.emplace_back(Box2D(box.x1, box.x1, box.y1, box.y1), 0, +1);
        corners.emplace_back(Box2D(box.x1, box.x1, box.y1, box.y1), 1, +1);
    }

    // ====================== Internal corners ====================== //
    // Corners must be added on the end of internal edges
    if (neighbor[QT::edge0N()] && neighbor[QT::edge1N()]
        && (!neighbor[QT::cornerNN()] && allocNeighbor[QT::cornerNN()]))
    {
        corners.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y0), 0, +1);
        corners.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y0), 1, +1);
    }

    if (neighbor[QT::edge0N()] && neighbor[QT::edge1P()]
        && (!neighbor[QT::cornerNP()] && allocNeighbor[QT::cornerNP()]))
    {
        corners.emplace_back(Box2D(box.x0, box.x0, box.y1, box.y1), 0, -1);
        corners.emplace_back(Box2D(box.x0, box.x0, box.y1, box.y1), 1, +1);
    }

    if (neighbor[QT::edge0P()] && neighbor[QT::edge1N()]
        && (!neighbor[QT::cornerPN()] && allocNeighbor[QT::cornerPN()]))
    {
        corners.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y0), 0, +1);
        corners.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y0), 1, -1);
    }

    if (neighbor[QT::edge0P()] && neighbor[QT::edge1P()]
        && (!neighbor[QT::cornerPP()] && allocNeighbor[QT::cornerPP()]))
    {
        corners.emplace_back(Box2D(box.x1, box.x1, box.y1, box.y1), 0, -1);
        corners.emplace_back(Box2D(box.x1, box.x1, box.y1, box.y1), 1, -1);
    }

    PLB_ASSERT(containsNoDuplicates(corners, false) && "Corners must be unique.")
    // PLB_ASSERT(corners.size() == 24 && "There are 24 directed corners in a box.");

    return corners;
}

std::vector<Corner> getBoundaryCorners(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor)
{
    std::vector<Corner> corners;

    if (bcNeighbor[QT::edge0N()]) {
        {
            if ((!neighbor[QT::edge1N()] && allocNeighbor[QT::edge1N()])
                && !bcNeighbor[QT::edge1N()]) {
                corners.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y0));
            }
            if ((!neighbor[QT::edge1P()] && allocNeighbor[QT::edge1P()])
                && !bcNeighbor[QT::edge1P()]) {
                corners.emplace_back(Box2D(box.x0, box.x0, box.y1, box.y1));
            }
        }
    }

    if (bcNeighbor[QT::edge0P()]) {
        {
            if ((!neighbor[QT::edge1N()] && allocNeighbor[QT::edge1N()])
                && !bcNeighbor[QT::edge1N()]) {
                corners.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y0));
            }
            if ((!neighbor[QT::edge1P()] && allocNeighbor[QT::edge1P()])
                && !bcNeighbor[QT::edge1P()]) {
                corners.emplace_back(Box2D(box.x1, box.x1, box.y1, box.y1));
            }
        }
    }

    if (bcNeighbor[QT::edge1N()]) {
        {
            if ((!neighbor[QT::edge0N()] && allocNeighbor[QT::edge0N()])
                && !bcNeighbor[QT::edge0N()]) {
                corners.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y0));
            }
            if ((!neighbor[QT::edge0P()] && allocNeighbor[QT::edge0P()])
                && !bcNeighbor[QT::edge0P()]) {
                corners.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y0));
            }
        }
    }

    if (bcNeighbor[QT::edge1P()]) {
        {
            if ((!neighbor[QT::edge0N()] && allocNeighbor[QT::edge0N()])
                && !bcNeighbor[QT::edge0N()]) {
                corners.emplace_back(Box2D(box.x0, box.x0, box.y1, box.y1));
            }
            if ((!neighbor[QT::edge0P()] && allocNeighbor[QT::edge0P()])
                && !bcNeighbor[QT::edge0P()]) {
                corners.emplace_back(Box2D(box.x1, box.x1, box.y1, box.y1));
            }
        }
    }

    PLB_ASSERT(containsNoDuplicates(corners, true) && "Corners must be unique.")

    return corners;
}

std::vector<DirectedCorner> getBoundaryDirectedCorners(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor)
{
    std::vector<DirectedCorner> corners;

    if (bcNeighbor[QT::edge0N()]) {
        {
            if ((!neighbor[QT::edge1N()] && allocNeighbor[QT::edge1N()])
                && !bcNeighbor[QT::edge1N()]) {
                corners.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y0), 1, -1);
            }
            if ((!neighbor[QT::edge1P()] && allocNeighbor[QT::edge1P()])
                && !bcNeighbor[QT::edge1P()]) {
                corners.emplace_back(Box2D(box.x0, box.x0, box.y1, box.y1), 1, -1);
            }
        }
    }

    if (bcNeighbor[QT::edge0P()]) {
        {
            if ((!neighbor[QT::edge1N()] && allocNeighbor[QT::edge1N()])
                && !bcNeighbor[QT::edge1N()]) {
                corners.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y0), 1, +1);
            }
            if ((!neighbor[QT::edge1P()] && allocNeighbor[QT::edge1P()])
                && !bcNeighbor[QT::edge1P()]) {
                corners.emplace_back(Box2D(box.x1, box.x1, box.y1, box.y1), 1, +1);
            }
        }
    }

    if (bcNeighbor[QT::edge1N()]) {
        {
            if ((!neighbor[QT::edge0N()] && allocNeighbor[QT::edge0N()])
                && !bcNeighbor[QT::edge0N()]) {
                corners.emplace_back(Box2D(box.x0, box.x0, box.y0, box.y0), 0, -1);
            }
            if ((!neighbor[QT::edge0P()] && allocNeighbor[QT::edge0P()])
                && !bcNeighbor[QT::edge0P()]) {
                corners.emplace_back(Box2D(box.x1, box.x1, box.y0, box.y0), 0, -1);
            }
        }
    }

    if (bcNeighbor[QT::edge1P()]) {
        {
            if ((!neighbor[QT::edge0N()] && allocNeighbor[QT::edge0N()])
                && !bcNeighbor[QT::edge0N()]) {
                corners.emplace_back(Box2D(box.x0, box.x0, box.y1, box.y1), 0, +1);
            }
            if ((!neighbor[QT::edge0P()] && allocNeighbor[QT::edge0P()])
                && !bcNeighbor[QT::edge0P()]) {
                corners.emplace_back(Box2D(box.x1, box.x1, box.y1, box.y1), 0, +1);
            }
        }
    }

    PLB_ASSERT(containsNoDuplicates(corners, true) && "Directed Corners must be unique.")

    return corners;
}

[[maybe_unused]] bool hasFinerNeighbor(QuadtreeGridStructure const &qgs, plint blockId)
{
    for (plint iA = 0; iA < 8; ++iA) {
        if (qgs.neighborIsAtFinerLevel(blockId, iA)) {
            return true;
        }
    }

    return false;
}

[[maybe_unused]] bool hasCoarserNeighbor(QuadtreeGridStructure const &qgs, plint blockId)
{
    for (plint iA = 0; iA < 8; ++iA) {
        if (qgs.neighborIsAtCoarserLevel(blockId, iA)) {
            return true;
        }
    }

    return false;
}

Array<bool, 8> getNeighbors(QuadtreeGridStructure const &qgs, plint blockId)
{
    Array<bool, 8> neighbors;

    for (plint iA = 0; iA < 8; ++iA) {
        neighbors[iA] =
            (qgs.neighborIsAtSameLevel(blockId, iA) || qgs.neighborIsAtFinerLevel(blockId, iA))
            && qgs.neighborIsAllocated(blockId, iA);
    }

    return neighbors;
}

Array<bool, 8> getBcNeighbors(QuadtreeGridStructure const &qgs, plint blockId)
{
    Array<bool, 8> neighbors;

    for (plint iA = 0; iA < 8; ++iA) {
        neighbors[iA] = qgs.neighborIsBoundary(blockId, iA);
    }

    return neighbors;
}

Array<bool, 8> getAllocatedNeighbors(QuadtreeGridStructure const &qgs, plint blockId)
{
    Array<bool, 8> neighbors;

    for (plint iA = 0; iA < 8; ++iA) {
        neighbors[iA] = qgs.neighborIsAllocated(blockId, iA);
    }

    return neighbors;
}

std::pair<plint, plint> getDirections(plint dir)
{
    switch (dir) {
    case 0:
        return std::make_pair<plint, plint>(QT::edge0N(), QT::edge0P());

    case 1:
        return std::make_pair<plint, plint>(QT::edge1N(), QT::edge1P());

    default:
        return std::make_pair<plint, plint>(-1, -1);
    }
}

Array<plint, 2> getEdgesIndices(
    plint dir, plint ori, const Array<bool, 8> &neighbors, const Array<bool, 8> &bcNeighbors,
    plint l1, plint l2)
{
    PLB_ASSERT((dir == 0 || dir == 1) && "Dir must be 0 or 1.")
    PLB_ASSERT((ori == -1 || ori == +1) && "Ori must be -1, or +1.")

    const std::pair<plint, plint> dirOne = getDirections((dir + 1) % 2);

    Array<plint, 2> dirOneExt(0, 0);

    if (dir == 0) {
        if (ori == +1) {
            if (neighbors[dirOne.first] && !bcNeighbors[dirOne.first] && neighbors[QT::cornerPN()])
            {
                dirOneExt[0] = l1;
            }
            if (neighbors[dirOne.second] && !bcNeighbors[dirOne.second]
                && neighbors[QT::cornerPP()]) {
                dirOneExt[1] = l2;
            }
        } else if (ori == -1) {
            if (neighbors[dirOne.first] && !bcNeighbors[dirOne.first] && neighbors[QT::cornerNN()])
            {
                dirOneExt[0] = l1;
            }
            if (neighbors[dirOne.second] && !bcNeighbors[dirOne.second]
                && neighbors[QT::cornerNP()]) {
                dirOneExt[1] = l2;
            }
        }
    } else if (dir == 1) {
        if (ori == +1) {
            if (neighbors[dirOne.first] && !bcNeighbors[dirOne.first] && neighbors[QT::cornerNP()])
            {
                dirOneExt[0] = l1;
            }
            if (neighbors[dirOne.second] && !bcNeighbors[dirOne.second]
                && neighbors[QT::cornerPP()]) {
                dirOneExt[1] = l2;
            }
        } else if (ori == -1) {
            if (neighbors[dirOne.first] && !bcNeighbors[dirOne.first] && neighbors[QT::cornerNN()])
            {
                dirOneExt[0] = l1;
            }
            if (neighbors[dirOne.second] && !bcNeighbors[dirOne.second]
                && neighbors[QT::cornerPN()]) {
                dirOneExt[1] = l2;
            }
        }
    }

    return dirOneExt;
}

[[maybe_unused]] void printBox(Box2D const &b, const std::string &name)
{
    pcout << name << " = { " << b.x0 << ", " << b.x1 << "; " << b.y0 << ", " << b.y1 << " }"
          << std::endl;
}

[[maybe_unused]] void printBoxes(
    std::vector<Box2D> const &b, const std::string &fname, plint level, double dx,
    Array<double, 3> const &pos)
{
    auto triangleSet = new TriangleSet<double>(DBL);
    for (const auto &iA : b) {
        Box2D btmp = iA.multiply(util::intTwoToThePower((int)level));
        plint lx = btmp.x1 - btmp.x0;
        plint ly = btmp.y1 - btmp.y0;
        TriangleSet<double> rectSet = constructRectangle<double>((double)lx, (double)ly, 2, 2);
        triangleSet->append(rectSet);
    }
    triangleSet->scale(dx);
    triangleSet->translate(pos);
    triangleSet->writeBinarySTL(fname);
    delete triangleSet;
}

[[maybe_unused]] void makeIntersectionsConsistent(
    const Box2D &box, const std::vector<Box2D> &boxes, std::vector<Box2D> &intBoxes)
{
    for (const auto &boxe : boxes) {
        Box2D bb;
        bool doesIntersect = intersect(box, boxe, bb);
        if (doesIntersect) {
            intBoxes.push_back(bb);
        }
    }
}

void getInterfaces(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor, plint overlapWidthCoarseUnits,
    std::vector<boxLogic2D::Edge>
        &coarseToFineEdgesFineUnits,  // used for recompose of   fine interface
    std::vector<boxLogic2D::DirectedEdge>
        &coarseToFineEdgesCoarseUnits,  // used for interpolation Processing Functionals (PF)

    std::vector<boxLogic2D::DirectedCorner>
        &coarseToFineCornersCoarseUnits,  // used for interpolation PF
    std::vector<boxLogic2D::DirectedEdge>
        &coarseToFineEdgesCoarseUnitsExtended,       // used for decompose of coarse interface
    std::vector<Box2D> &fineToCoarseEdgesFineUnits,  // used for decompose of fine interfare
    std::vector<boxLogic2D::Edge>
        &fineToCoarseEdgesCoarseUnits,  // used for filtering and recompose of coarse interface

    std::vector<boxLogic2D::DirectedCorner>
        &coarseToFineBoundaryCornersCoarseUnits,  // special inepolation for BC corner

    std::vector<boxLogic2D::Corner>
        &fineToCoarseBoundaryCornersCoarseUnits  // used for interpolation PF)
)
{
    // No neighbors of the same level and no coarser neighbors
    // therefore one must first reduce the size of the Box3D in the
    // in the x1, y1, z1 direction.

    // =========== Coarse to Fine interfaces ================= //

    // this box represents the interface Coarse to fine, in fine units
    Box2D coarseToFineBoxFineUnits = Box2D(
        box.x0, box.x1 - !(neighbor[QT::edge0P()]), box.y0, box.y1 - !(neighbor[QT::edge1P()]));

    // from fine to coarse one does not need directed planes/edges/corners.
    // Nevertheless this contains only the interior of the surfaces of the
    // Box3D and therefore the edges/corners must be added
    std::vector<boxLogic2D::DirectedEdge> coarseToFineEdgesFineUnitsTmp =
        boxLogic2D::getDirectedEdges(coarseToFineBoxFineUnits, neighbor, bcNeighbor, allocNeighbor);

    // there will the interface boxes which are extended by 1 fine lattice points in
    // each direction normal to the plane because the planes are defined without the edges.
    for (auto &iA : coarseToFineEdgesFineUnitsTmp) {
        plint dir = iA.direction;
        plint ori = iA.orientation;
        Array<plint, 2> nEdge = getEdgesIndices(dir, ori, neighbor, bcNeighbor, 2, 1);

        coarseToFineEdgesFineUnits.emplace_back(
            iA.bb.enlargeInNormalPlane(1, iA.direction).enlargeInNormalPlane(nEdge, dir));
    }

    // The box must be enlarged in the direction where there is a neighbor of the same level.
    //    Array<plint, 4> enlargeAryCoarse(
    //        -neighbor[QT::edge0N()], neighbor[QT::edge0P()], -neighbor[QT::edge1N()],
    //        neighbor[QT::edge1P()]);
    // this box represents the interface Coarse to fine, in coarse units
    Box2D coarseToFineBoxCoarseUnits = coarseToFineBoxFineUnits.divide(2);
    std::vector<boxLogic2D::DirectedEdge> coarseToFineEdgesCoarseUnitsTmp =
        boxLogic2D::getDirectedEdges(
            coarseToFineBoxCoarseUnits, neighbor, bcNeighbor, allocNeighbor);
    for (auto &iA : coarseToFineEdgesCoarseUnitsTmp) {
        int dir = iA.direction;
        int ori = iA.orientation;

        std::pair<plint, plint> dirOne = getDirections((dir + 1) % 2);
        Array<plint, 2> nCellsOne(neighbor[dirOne.first], neighbor[dirOne.second]);

        Array<plint, 2> nEdge = getEdgesIndices(dir, ori, neighbor, bcNeighbor, 2, 2);

        boxLogic2D::DirectedEdge dEdge(iA.bb.enlargeInNormalPlane(nCellsOne, dir), dir, ori);

        // enlarge to account for the eventual extra cells needed for interpolation
        coarseToFineEdgesCoarseUnits.push_back(dEdge);

        nCellsOne = Array<plint, 2>(
            2 * (!neighbor[dirOne.first] && !bcNeighbor[dirOne.first]) + bcNeighbor[dirOne.first],
            2 * (!neighbor[dirOne.second] && !bcNeighbor[dirOne.second])
                + bcNeighbor[dirOne.second]);

        // enlarge to account for the eventual extra cells needed for interpolation
        coarseToFineEdgesCoarseUnitsExtended.emplace_back(
            dEdge.bb.enlargeInNormalPlane(nCellsOne + nEdge, dir), dir, ori);
    }

    std::vector<boxLogic2D::DirectedCorner> coarseToFineCornersCoarseUnitsTmp =
        boxLogic2D::getDirectedCorners(
            coarseToFineBoxCoarseUnits, neighbor, bcNeighbor,
            allocNeighbor);  // used for interpolation PF;

    coarseToFineCornersCoarseUnits.insert(
        coarseToFineCornersCoarseUnits.end(), coarseToFineCornersCoarseUnitsTmp.begin(),
        coarseToFineCornersCoarseUnitsTmp.end());

    std::vector<boxLogic2D::DirectedCorner> coarseToFineBoundaryCornersCoarseUnitsTmp =
        boxLogic2D::getBoundaryDirectedCorners(
            coarseToFineBoxCoarseUnits, neighbor, bcNeighbor,
            allocNeighbor);  // used for special interpolation of corners.

    coarseToFineBoundaryCornersCoarseUnits.insert(
        coarseToFineBoundaryCornersCoarseUnits.end(),
        coarseToFineBoundaryCornersCoarseUnitsTmp.begin(),
        coarseToFineBoundaryCornersCoarseUnitsTmp.end());

    // =========== Fine to Coarse interfaces ================= //

    plint dx0 =
        ((!neighbor[QT::edge0N()] && allocNeighbor[QT::edge0N()])) - bcNeighbor[QT::edge0N()];
    plint dx1 =
        ((!neighbor[QT::edge0P()] && allocNeighbor[QT::edge0P()])) - bcNeighbor[QT::edge0P()];
    plint dy0 =
        ((!neighbor[QT::edge1N()] && allocNeighbor[QT::edge1N()])) - bcNeighbor[QT::edge1N()];
    plint dy1 =
        ((!neighbor[QT::edge1P()] && allocNeighbor[QT::edge1P()])) - bcNeighbor[QT::edge1P()];

    Array<plint, 4> enlargeAry(2 * dx0, -2 * dx1, 2 * dy0, -2 * dy1);
    // this box represents the interface Coarse to fine, in fine units
    Box2D fineToCoarseBoxFineUnitsTmp =
        coarseToFineBoxFineUnits.enlarge(overlapWidthCoarseUnits * enlargeAry);
    // this box represents the interface Coarse to fine, in coarse units
    Box2D fineToCoarseBoxCoarseUnits = fineToCoarseBoxFineUnitsTmp.divide(2);

    // in order to be generic the fine units box must be correct by 1 node
    // in he directions where there is a neighbor
    // Array<plint,6> correctAry(+dx0,-dx1, +dy0, -dy1, +dz0, -dz1);
    // Box3D fineToCoarseBoxFineUnits = fineToCoarseBoxFineUnitsTmp.enlarge(correctAry);
    Box2D fineToCoarseBoxFineUnits = fineToCoarseBoxFineUnitsTmp;

    // from fine to coarse one does not need directed planes/edges/corners
    // where the fine lattice is decomposed (must be enlarged because)
    // the nodes will be filtered.
    std::vector<boxLogic2D::DirectedEdge> fineToCoarseEdgesFineUnitsTmp =
        boxLogic2D::getDirectedEdges(fineToCoarseBoxFineUnits, neighbor, bcNeighbor, allocNeighbor);
    for (auto &iA : fineToCoarseEdgesFineUnitsTmp) {
        // the boxes must be enlarged in the direction parallel to the normal
        // of the plane by 1 and 2 in the others beucase the planes are only taking
        // into account the interior of a face of the Box3D.

        plint dir = iA.direction;
        plint ori = iA.orientation;
        std::pair<plint, plint> dirOne = getDirections((dir + 1) % 2);
        // Array<plint,2> nCellsOne(!neighbor[dirOne.first] && bcNeighbor[dirOne.first],
        // !neighbor[dirOne.second] && bcNeighbor[dirOne.second]);
        Array<plint, 2> nCellsOne(!neighbor[dirOne.first], !neighbor[dirOne.second]);

        Array<plint, 2> nEdge = getEdgesIndices(dir, ori, neighbor, bcNeighbor, 5, 4);

        Array<plint, 4> bcAry(
            -!bcNeighbor[QT::edge0N()], !bcNeighbor[QT::edge0P()], -!bcNeighbor[QT::edge1N()],
            !bcNeighbor[QT::edge1P()]);
        fineToCoarseEdgesFineUnits.push_back(
            iA.bb.enlarge(bcAry).enlargeInNormalPlane(nCellsOne + nEdge, dir));
    }

    std::vector<boxLogic2D::DirectedEdge> fineToCoarseEdgesCoarseUnitsTmp =
        boxLogic2D::getCompleteDirectedEdges(
            fineToCoarseBoxCoarseUnits, neighbor, bcNeighbor, allocNeighbor);
    for (auto &iA : fineToCoarseEdgesCoarseUnitsTmp) {
        plint dir = iA.direction;
        plint ori = iA.orientation;

        Array<plint, 2> nEdge = getEdgesIndices(dir, ori, neighbor, bcNeighbor, 2, 2);

        Array<plint, 4> bcAry(
            bcNeighbor[QT::edge0N()], -bcNeighbor[QT::edge0P()], bcNeighbor[QT::edge1N()],
            -bcNeighbor[QT::edge1P()]);

        fineToCoarseEdgesCoarseUnits.emplace_back(
            iA.bb.enlargeInNormalPlane(nEdge, dir).enlarge(bcAry));
        // fineToCoarsePlanesCoarseUnits.push_back(
        //             fineToCoarsePlanesCoarseUnitsTmp[iA].bb );
    }

    std::vector<boxLogic2D::Corner> fineToCoarseBoundaryCornersCoarseUnitsTmp =
        boxLogic2D::getBoundaryCorners(
            fineToCoarseBoxCoarseUnits, neighbor, bcNeighbor,
            allocNeighbor);  // used for only copy of boundary edges

    fineToCoarseBoundaryCornersCoarseUnits.insert(
        fineToCoarseBoundaryCornersCoarseUnits.end(),
        fineToCoarseBoundaryCornersCoarseUnitsTmp.begin(),
        fineToCoarseBoundaryCornersCoarseUnitsTmp.end());
}

}  // namespace plb::boxLogic2D
