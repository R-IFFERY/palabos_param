

#ifndef BOX_LOGIC_2D_H
#define BOX_LOGIC_2D_H

#include <string>
#include <vector>

#include "core/array.h"
#include "core/geometry2D.h"
#include "core/globalDefs.h"
#include "gridRefinement/quadtree.h"
#include "gridRefinement/quadtreeGridGenerator.h"

namespace plb {

namespace boxLogic2D {

// A Edge is defined by a Box2D which has
// two coordinates which are equal (either x0=x1, y0=y1)
struct Edge {
    Edge(Box2D bb_) : bb(bb_)
    {
        PLB_ASSERT(
            ((bb.x0 == bb.x1) || (bb.y0 == bb.y1))
            && "The box must define a edge therefore two coordinates must be the same.")
    }
    virtual ~Edge() { }
    virtual std::string toStr() const
    {
        return " Edge = (" + util::val2str(bb.x0) + ", " + util::val2str(bb.x1) + ", "
               + util::val2str(bb.y0) + ", " + util::val2str(bb.y1) + ", " + ")";
    }

    virtual plint nCells() const
    {
        return bb.nCells();
    }

    bool operator==(Edge const &rhs) const
    {
        return bb == rhs.bb;
    }

    Box2D bb;
};

// A directed edge is defined by a edge and its normal vector
// (the nomral is along
// one of the principal axes: x=0, y=1).
struct DirectedEdge : public Edge {
    DirectedEdge(Box2D bb_, int direction_, int orientation_) :
        Edge(bb_),
        direction(direction_),
        orientation(orientation_) {
            PLB_ASSERT((direction == 0 || direction == 1) && "Direction must be 0 or 1(x, y).")

                PLB_ASSERT(
                    (orientation == -1 || orientation == +1) && "Orientation must be -1 or +1.")}

        std::string toStr() const
    {
        return Edge::toStr() + " , direction = " + util::val2str(direction)
               + " , orientation = " + util::val2str(orientation) + ".";
    }

    plint nCells() const
    {
        return bb.nCells();
    }

    bool operator==(DirectedEdge const &rhs) const
    {
        return bb == rhs.bb && direction == rhs.direction && orientation == rhs.orientation;
    }

    int direction, orientation;
};

// A Corner is defined by a Box2D which has
// four coordinates which are equal (or x0=x1 && y0=y1)
struct Corner {
    Corner(Box2D bb_) : bb(bb_)
    {
        PLB_ASSERT(
            (bb.x0 == bb.x1 && bb.y0 == bb.y1)
            && "The box must define a corner therefore all coordinates must be the same.")
    }
    virtual ~Corner() { }
    virtual std::string toStr() const
    {
        return "Corner = (" + util::val2str(bb.x0) + ", " + util::val2str(bb.x1) + ", "
               + util::val2str(bb.y0) + ", " + util::val2str(bb.y1) + ", " + ")";
    }

    virtual plint nCells() const
    {
        return bb.nCells();
    }

    bool operator==(Corner const &rhs) const
    {
        return bb == rhs.bb;
    }

    Box2D bb;
};

// A DirectedCorner is a Corner where one defines the plane it is adjacent to (planeDir).
// The directions are the orientations pointing on the "outside" of the corner.
struct DirectedCorner : public Corner {
    DirectedCorner(Box2D bb_, int edgeDir_, int dir1_) :
        Corner(bb_),
        edgeDir(edgeDir_),
        dir1(dir1_) {
            PLB_ASSERT((edgeDir == 0 || edgeDir == 1) && "The planeDir must be 0, or 1.")
                PLB_ASSERT((dir1 == -1 || dir1 == +1) && "The dir1 and dir2 must be -1 or +1.")}

        std::string toStr() const
    {
        return Corner::toStr() + " , planeDir = " + util::val2str(edgeDir)
               + " , dir1 = " + util::val2str(dir1);
    }

    plint nCells() const
    {
        return bb.nCells();
    }

    bool operator==(DirectedCorner const &rhs) const
    {
        return bb == rhs.bb && edgeDir == rhs.edgeDir && dir1 == rhs.dir1;
    }

    int edgeDir, dir1;
};

// does a vector of boxes have two identical boxes?
// if the size of the box is of 1, then an exception can be made
template <class Boundary>
bool containsDuplicates(const std::vector<Boundary> &boxes, bool exceptSizeOne);
template <class Box>
bool containsNoDuplicates(const std::vector<Box> &boxes, bool exceptSizeOne);
template <class Surf>
std::vector<Surf> merge(const std::vector<Surf> &origBoxes);

/// If the two edges can be merged into one, do it, and write the result
///   into the first edge. Return value states if merging was successful.
bool merge(Edge &e1, Edge const &e2);
/// If the two corners can be merged into one, do it, and write the result
///   into the first corner. Return value states if merging was successful.
bool merge(Corner &c1, Corner const &c2);

/// If the two directed edges can be merged into one, do it, and write the result
///   into the first directed edge. Return value states if merging was successful.
bool merge(DirectedEdge &e1, DirectedEdge const &e2);
/// If the two directed corners can be merged into one, do it, and write the result
///   into the first directed corner. Return value states if merging was successful.
bool merge(DirectedCorner &c1, DirectedCorner const &c2);

/// The global ordering on boxes has no specific interpretation, but
///   is useful to hold boxes in ordered data structures like sets.
bool operator<(std::pair<plint, Box2D> const &box1, std::pair<plint, Box2D> const &box2);

// returns the corners of a box (excluding the corner points)
[[maybe_unused]] std::vector<Corner> getCorners(const Box2D &box);

[[maybe_unused]] bool thicknessOne(std::vector<Box2D> &b);
[[maybe_unused]] std::vector<Box2D> removeOverlapsOfBoxes(const std::vector<Box2D> &origBoxes);
// returns the planes of a box (excluding the edges and corners)
// the neighbor array says if in one of the 3 axes and 2 directions there
// is a neighbor with the same grid level or no grid level (in this case neighbor is true)
std::vector<DirectedEdge> getDirectedEdges(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor);

std::vector<DirectedEdge> getCompleteDirectedEdges(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor);

std::vector<DirectedCorner> getDirectedCorners(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor);
// returns the planes of a box (excluding the edges and corners)
std::vector<Corner> getBoundaryCorners(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor);
// returns the corners of a box (excluding the corner points)
std::vector<DirectedCorner> getBoundaryDirectedCorners(
    const Box2D &box, const Array<bool, 8> &neighbor, const Array<bool, 8> &bcNeighbor,
    const Array<bool, 8> &allocNeighbor);

[[maybe_unused]] bool hasFinerNeighbor(QuadtreeGridStructure const &qgs, plint blockId);

[[maybe_unused]] bool hasCoarserNeighbor(QuadtreeGridStructure const &qgs, plint blockId);

Array<bool, 8> getNeighbors(QuadtreeGridStructure const &qgs, plint blockId);

Array<bool, 8> getBcNeighbors(QuadtreeGridStructure const &qgs, plint blockId);

Array<bool, 8> getAllocatedNeighbors(QuadtreeGridStructure const &qgs, plint blockId);

std::pair<plint, plint> getDirections(plint dir);

Array<plint, 2> getEdgesIndices(
    plint dir, plint ori, const Array<bool, 8> &neighbors, const Array<bool, 8> &bcNeighbors,
    plint l1 = 1, plint l2 = 1);

[[maybe_unused]] void printBox(Box2D const &b, const std::string &name);

[[maybe_unused]] void printBoxes(
    std::vector<Box2D> const &b, std::string name, plint level, double dx,
    Array<double, 3> const &pos);

[[maybe_unused]] void makeIntersectionsConsistent(
    const Box2D &box, const std::vector<Box2D> &boxes, std::vector<Box2D> &intBoxes);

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
);

}  // namespace boxLogic2D

}  // namespace plb

#endif  // BOX_LOGIC_2D_H
