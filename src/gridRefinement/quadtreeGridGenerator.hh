/* This file is part of the Palabos library.
 *
 * The Palabos softare is developed since 2011 by FlowKit-Numeca Group Sarl
 * (Switzerland) and the University of Geneva (Switzerland), which jointly
 * own the IP rights for most of the code base. Since October 2019, the
 * Palabos project is maintained by the University of Geneva and accepts
 * source code contributions from the community.
 *
 * Contact:
 * Jonas Latt
 * Computer Science Department
 * University of Geneva
 * 7 Route de Drize
 * 1227 Carouge, Switzerland
 * jonas.latt@unige.ch
 *
 * The most recent release of Palabos can be downloaded at
 * <https://palabos.unige.ch/>
 *
 * The library Palabos is free software: you can redistribute it and/or
 * modify it under the terms of the GNU Affero General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * The library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Affero General Public License for more details.
 *
 * You should have received a copy of the GNU Affero General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef QUADTREE_GRID_GENERATOR_HH
#define QUADTREE_GRID_GENERATOR_HH

#include <cmath>
#include <cstdio>
#include <limits>

#include "gridRefinement/quadtree.h"
#include "gridRefinement/quadtree.hh"
#include "gridRefinement/quadtreeGridGenerator.h"
#include "io/imageWriter.h"
#include "io/parallelIO.h"
#include "offLattice/triangleSet.h"
#include "offLattice/triangleSet.hh"
#include "offLattice/triangleSetGenerator.h"
#include "offLattice/triangleSetGenerator.hh"

namespace plb {

template <typename T>
QuadtreeData<T>::QuadtreeData(Rect<T> const &rect_) :
    rect(rect_),
    touch(true),
    bulk(-1, -1, -1, -1),
    blockId(-10),  // Value used for debugging.
    isOverlap(false),
    allocate(true),
    processId(-1)
{ }

namespace quadtreeDataUtil {

template <typename T>
bool isAllocatableLeaf(QuadtreeNode<QuadtreeData<T> > *node)
{
    return (node->isLeaf && node->data->allocate);
}

template <typename T>
bool isOverlap(QuadtreeNode<QuadtreeData<T> > *node)
{
    return (node->data->isOverlap);
}

template <typename T>
bool isAllocatable(QuadtreeNode<QuadtreeData<T> > *node)
{
    return (isAllocatableLeaf(node) || isOverlap(node));
}

template <typename T>
Rect<T> getQuadrant(Rect<T> const &rect, int i)
{
    PLB_ASSERT(i >= 0 && i < 4);

    int y = i % 2;
    int x = (i / 2) % 2;

    T dx = (T)0.5 * (rect.x1() - rect.x0());
    T dy = (T)0.5 * (rect.y1() - rect.y0());

    Rect<T> quadrant;
    quadrant.x0() = rect.x0() + (T)x * dx;
    quadrant.y0() = rect.y0() + (T)y * dy;
    quadrant.x1() = quadrant.x0() + dx;
    quadrant.y1() = quadrant.y0() + dy;
    return (quadrant);
}

template <typename T>
void getAllocatedMinMaxQuadtreeLeafNodeLevels(
    QuadtreeNode<QuadtreeData<T> > *root, int &minLevel, int &maxLevel)
{
    // minLevel and maxLevel must be properly initialized before calling this function.
    if (root == 0) {
        return;
    }

    if (isAllocatableLeaf(root)) {
        minLevel = std::min(minLevel, root->level);
        maxLevel = std::max(maxLevel, root->level);
    } else {
        for (int i = 0; i < 4; i++) {
            QuadtreeNode<QuadtreeData<T> > *child = root->child[i];
            if (child != 0) {
                getAllocatedMinMaxQuadtreeLeafNodeLevels(child, minLevel, maxLevel);
            }
        }
    }
}

}  // namespace quadtreeDataUtil

template <typename T>
void AssignQuadtreeData<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if (node->data == 0 && node->parent != 0) {
        Rect<T> const &parentRect = node->parent->data->rect;
        Rect<T> childRect(getQuadrant(parentRect, quadtreeChildType(node)));
        QuadtreeData<T> *childData = new QuadtreeData<T>(childRect);
        node->data = childData;
    }
}

template <typename T>
GridDensityFunction<T>::GridDensityFunction(std::string fileName, bool boundFromBelow)
{
    plbIOErrorIfCannotOpenFileForReading(fileName);
    std::ifstream file(fileName.c_str());

    file >> rect.x0();
    file >> rect.x1();
    file >> rect.y0();
    file >> rect.y1();

    file >> dx;

    file >> nx;
    file >> ny;

    gridDensity = new ScalarField2D<T>(nx, ny);
    for (plint iX = 0; iX < nx; iX++) {
        for (plint iY = 0; iY < ny; iY++) {
            file >> gridDensity->get(iX, iY);
        }
    }

    file.close();

    // Bound the grid density function.
    existNegativeValues = false;
    for (plint iX = 0; iX < nx; iX++) {
        for (plint iY = 0; iY < ny; iY++) {
            T &value = gridDensity->get(iX, iY);
            if (value > (T)1) {
                value = (T)1;
            } else if (value < (T)0) {
                existNegativeValues = true;
                if (boundFromBelow) {
                    value = (T)0;
                }
            }
        }
    }
}

template <typename T>
GridDensityFunction<T>::GridDensityFunction(
    Rect<T> const &rect_, T dx_, ScalarField2D<T> const &gridDensity_, bool boundFromBelow) :
    rect(rect_), dx(dx_)
{
    gridDensity = new ScalarField2D<T>(gridDensity_);
    nx = gridDensity->getNx();
    ny = gridDensity->getNy();

    // Bound the grid density function.
    existNegativeValues = false;
    for (plint iX = 0; iX < nx; iX++) {
        for (plint iY = 0; iY < ny; iY++) {
            T &value = gridDensity->get(iX, iY);
            if (value > (T)1) {
                value = (T)1;
            } else if (value < (T)0) {
                existNegativeValues = true;
                if (boundFromBelow) {
                    value = (T)0;
                }
            }
        }
    }
}

template <typename T>
GridDensityFunction<T>::GridDensityFunction(GridDensityFunction<T> const &rhs) :
    rect(rhs.rect), dx(rhs.dx), nx(rhs.nx), ny(rhs.ny), existNegativeValues(rhs.existNegativeValues)
{
    gridDensity = new ScalarField2D<T>(*rhs.gridDensity);
}

template <typename T>
void GridDensityFunction<T>::swap(GridDensityFunction<T> &rhs)
{
    std::swap(rect, rhs.rect);
    std::swap(dx, rhs.dx);
    std::swap(nx, rhs.nx);
    std::swap(ny, rhs.ny);
    std::swap(gridDensity, rhs.gridDensity);
    std::swap(existNegativeValues, rhs.existNegativeValues);
}

template <typename T>
GridDensityFunction<T> &GridDensityFunction<T>::operator=(GridDensityFunction<T> const &rhs)
{
    GridDensityFunction<T>(rhs).swap(*this);
    return (*this);
}

template <typename T>
GridDensityFunction<T> *GridDensityFunction<T>::clone() const
{
    return (new GridDensityFunction<T>(*this));
}

template <typename T>
GridDensityFunction<T>::~GridDensityFunction()
{
    delete gridDensity;
}

template <typename T>
bool GridDensityFunction<T>::hasNegativeValues() const
{
    return (existNegativeValues);
}

// The grid density function takes values in [0, 1], or negative values in regions where the user
// explicitly does not want blocks to be allocated (like inside a solid object for example).
template <typename T>
T GridDensityFunction<T>::operator()(Array<T, 2> const &pos) const
{
    T x = (pos[0] - rect.x0()) / dx;
    T y = (pos[1] - rect.y0()) / dx;

    if (x <= (T)0 || x >= (T)(nx - 1) || y <= (T)0 || y >= (T)(ny - 1)) {
        return (0);
    }

    Array<T, 2> position(x, y);

    return (linearInterpolateScalarField(*gridDensity, position));
}

// The grid density function takes values in [0, 1], or negative values in regions where the user
// explicitly does not want blocks to be allocated (like inside a solid object for example).
template <typename T>
T GridDensityFunction<T>::operator()(Rect<T> const &c) const
{
    plint x0 = (plint)((c.x0() - rect.x0()) / dx);
    plint y0 = (plint)((c.y0() - rect.y0()) / dx);

    plint x1 = (plint)((c.x1() - rect.x0()) / dx) + 1;
    plint y1 = (plint)((c.y1() - rect.y0()) / dx) + 1;

    /*
    plint x0 = util::roundToInt((c.x0() - cuboid.x0()) / dx);
    plint y0 = util::roundToInt((c.y0() - cuboid.y0()) / dx);
    plint z0 = util::roundToInt((c.z0() - cuboid.z0()) / dx);

    plint x1 = util::roundToInt((c.x1() - cuboid.x0()) / dx);
    plint y1 = util::roundToInt((c.y1() - cuboid.y0()) / dx);
    plint z1 = util::roundToInt((c.z1() - cuboid.z0()) / dx);
    */

    Box2D domain(x0, x1, y0, y1);
    Box2D boundingBox(gridDensity->getBoundingBox());
    Box2D intersection;
    if (intersect(domain, boundingBox, intersection)) {
        T maxGridDensity = -std::numeric_limits<T>::max();
        for (plint iX = intersection.x0; iX <= intersection.x1; iX++) {
            for (plint iY = intersection.y0; iY <= intersection.y1; iY++) {
                maxGridDensity = std::max(maxGridDensity, gridDensity->get(iX, iY));
            }
        }
        return (maxGridDensity);
    }

    return (0);
}

template <typename T>
RefineQuadtree<T>::RefineQuadtree(
    GridDensityFunction<T> const &gridDensityFunction_, T gridDensityScaleFactor_,
    int minLeafLevel_, int maxLeafLevel_, bool useSamples_, plint numSamples_) :
    gridDensityFunction(gridDensityFunction_),
    gridDensityScaleFactor(gridDensityScaleFactor_),
    minLeafLevel(minLeafLevel_),
    maxLeafLevel(maxLeafLevel_),
    useSamples(useSamples_),
    numSamples(numSamples_),
    refined(false)
{ }

template <typename T>
void RefineQuadtree<T>::reset()
{
    refined = false;
}

template <typename T>
bool RefineQuadtree<T>::refinedQuadtree() const
{
    return (refined);
}

template <typename T>
void RefineQuadtree<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if (isAllocatableLeaf(node) && node->data->touch) {
        if (node->level < minLeafLevel) {
            splitQuadtreeNode(node, assignQuadtreeData);
            refined = true;
        } else {
            Rect<T> const &rect = node->data->rect;
            T continuousLevel = -std::numeric_limits<T>::max();
            if (useSamples) {
                plint numSamplesAtLevel = numSamples;
                if (numSamplesAtLevel < 2) {
                    numSamplesAtLevel = util::intTwoToThePower(maxLeafLevel - node->level) + 1;
                    // numSamplesAtLevel = util::intTwoToThePower(maxLeafLevel + 1 - node->level) +
                    // 1;
                }
                continuousLevel = (maxLeafLevel - minLeafLevel)
                                      * getMaxScaledGridDensityFromPoints(rect, numSamplesAtLevel)
                                  + minLeafLevel;
            } else {
                continuousLevel =
                    (maxLeafLevel - minLeafLevel) * getMaxScaledGridDensityFromVolumes(rect)
                    + minLeafLevel;
            }

            // plint discreteLevel = (int) continuousLevel;
            // plint discreteLevel = (int) continuousLevel + 1;
            plint discreteLevel = util::roundToInt(continuousLevel);
            if (node->level < discreteLevel) {
                splitQuadtreeNode(node, assignQuadtreeData);
                refined = true;
            } else {
                node->data->touch = false;
            }
        }
    }
}

template <typename T>
T RefineQuadtree<T>::getMaxScaledGridDensityFromPoints(Rect<T> const &rect, plint n) const
{
    T a = (T)1 / (T)(n - 1);
    T dx = a * (rect.x1() - rect.x0());
    T dy = a * (rect.y1() - rect.y0());
    T maxVal = -std::numeric_limits<T>::max();
    for (plint i = 0; i < n; i++) {
        T x = rect.x0() + (T)i * dx;
        for (plint j = 0; j < n; j++) {
            T y = rect.y0() + (T)j * dy;
            Array<T, 2> pos(x, y);
            maxVal = std::max(maxVal, gridDensityFunction(pos));
        }
    }
    maxVal *= gridDensityScaleFactor;
    maxVal = maxVal > (T)1 ? (T)1 : maxVal;
    return (maxVal);
}

template <typename T>
T RefineQuadtree<T>::getMaxScaledGridDensityFromVolumes(Rect<T> const &rect) const
{
    T maxVal = gridDensityFunction(rect);
    maxVal *= gridDensityScaleFactor;
    maxVal = maxVal > (T)1 ? (T)1 : maxVal;
    return (maxVal);
}

template <typename T>
CalibrateQuadtree<T>::CalibrateQuadtree() : calibrated(false)
{ }

template <typename T>
void CalibrateQuadtree<T>::reset()
{
    calibrated = false;
}

template <typename T>
bool CalibrateQuadtree<T>::calibratedQuadtree() const
{
    return (calibrated);
}

template <typename T>
void CalibrateQuadtree<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if (isAllocatableLeaf(node)) {
        std::vector<QuadtreeNode<QuadtreeData<T> > *> neighbors =
            gatherQuadtreeGreaterEqualNeighbors(node);
        for (int i = 0; i < (int)neighbors.size(); i++) {
            if (neighbors[i] != 0 && isAllocatableLeaf(neighbors[i])
                && node->level > neighbors[i]->level + 1) {
                splitQuadtreeNode(neighbors[i], assignQuadtreeData);
                calibrated = true;
            }
        }
    }
}

template <typename T>
DeallocateQuadtreeLeafNodes<T>::DeallocateQuadtreeLeafNodes(
    GridDensityFunction<T> const &gridDensityFunction_, int maxLeafLevel_, bool useSamples_,
    plint numSamples_) :
    gridDensityFunction(gridDensityFunction_),
    maxLeafLevel(maxLeafLevel_),
    useSamples(useSamples_),
    numSamples(numSamples_)
{ }

template <typename T>
void DeallocateQuadtreeLeafNodes<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if (isAllocatableLeaf(node)) {
        Rect<T> const &rect = node->data->rect;
        bool isMaxGridDensityNegative = false;
        if (useSamples) {
            plint numSamplesAtLevel = numSamples;
            if (numSamplesAtLevel < 2) {
                numSamplesAtLevel = util::intTwoToThePower(maxLeafLevel - node->level) + 1;
                // numSamplesAtLevel = util::intTwoToThePower(maxLeafLevel + 1 - node->level) + 1;
            }
            isMaxGridDensityNegative = isMaxGridDensityNegativeOnPoints(rect, numSamplesAtLevel);
        } else {
            isMaxGridDensityNegative = isMaxGridDensityNegativeInVolumes(rect);
        }
        if (isMaxGridDensityNegative) {
            node->data->allocate = false;
        }
    }
}

template <typename T>
bool DeallocateQuadtreeLeafNodes<T>::isMaxGridDensityNegativeOnPoints(
    Rect<T> const &rect, plint n) const
{
    T a = (T)1 / (T)(n - 1);
    T dx = a * (rect.x1() - rect.x0());
    T dy = a * (rect.y1() - rect.y0());
    T maxVal = -std::numeric_limits<T>::max();
    for (plint i = 0; i < n; i++) {
        T x = rect.x0() + (T)i * dx;
        for (plint j = 0; j < n; j++) {
            T y = rect.y0() + (T)j * dy;
            Array<T, 2> pos(x, y);
            maxVal = std::max(maxVal, gridDensityFunction(pos));
        }
    }
    return (maxVal < (T)0);
}

template <typename T>
bool DeallocateQuadtreeLeafNodes<T>::isMaxGridDensityNegativeInVolumes(Rect<T> const &rect) const
{
    T maxVal = gridDensityFunction(rect);
    return (maxVal < (T)0);
}

template <typename T>
CountQuadtreeLeafNodes<T>::CountQuadtreeLeafNodes() : numLeaves(0)
{ }

template <typename T>
void CountQuadtreeLeafNodes<T>::reset()
{
    numLeaves = 0;
}

template <typename T>
plint CountQuadtreeLeafNodes<T>::getNumLeafNodes() const
{
    return (numLeaves);
}

template <typename T>
void CountQuadtreeLeafNodes<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if (isAllocatableLeaf(node)) {
        numLeaves++;
    }
}

template <typename T>
void GatherQuadtreeLeafRects<T>::reset()
{
    rects.clear();
}

template <typename T>
std::vector<Rect<T> > const &GatherQuadtreeLeafRects<T>::getRects() const
{
    return (rects);
}

template <typename T>
void GatherQuadtreeLeafRects<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if (isAllocatableLeaf(node)) {
        rects.push_back(node->data->rect);
    }
}

template <typename T>
void TouchAllQuadtreeNodes<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    node->data->touch = true;
}

template <typename T>
void AssignQuadtreeOverlapNodes<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if (isAllocatableLeaf(node)) {
        QuadtreeNode<QuadtreeData<T> > *parent = node->parent;
        if (parent != 0 && parent->data->touch) {
            parent->data->isOverlap = false;
            std::vector<QuadtreeNode<QuadtreeData<T> > *> neighbors =
                gatherQuadtreeEqualNeighbors(parent);
            for (int i = 0; i < (int)neighbors.size(); i++) {
                if (neighbors[i] != 0 && isAllocatableLeaf(neighbors[i])) {
                    parent->data->isOverlap = true;
                    break;
                }
            }
            parent->data->touch = false;
        }
    }
}

template <typename T>
void CheckQuadtreeOverlapNodes<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    typedef QuadtreeTables QT;
    using namespace quadtreeDataUtil;

    if (isOverlap(node)) {
        /*
        PLB_ASSERT(!node->isLeaf);
        int numCoupledChildren = 0;
        std::vector<QuadtreeNode<QuadtreeData<T> >*> neighbors = gatherQuadtreeEqualNeighbors(node);
        for (int i = 0; i < (int) neighbors.size(); i++) {
            if (neighbors[i] != 0 && isAllocatableLeaf(neighbors[i])) {
                for (int j = 0; j < 8; j++) {
                    if (QT::adj(i, j) && isAllocatable(node->child[j])) {
                        numCoupledChildren++;
                        PLB_ASSERT(!isOverlap(node->child[j]));
                    }
                }
            }
        }
        PLB_ASSERT(numCoupledChildren > 0);
        */

        PLB_ASSERT(!node->isLeaf);
        int numCoupledChildren = 0;
        std::vector<QuadtreeNode<QuadtreeData<T> > *> neighbors =
            gatherQuadtreeEqualNeighbors(node);
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < (int)neighbors.size(); j++) {
                if (QT::adj(j, i) && neighbors[j] != 0 && isAllocatableLeaf(neighbors[j])
                    && isAllocatable(node->child[i]))
                {
                    numCoupledChildren++;
                    PLB_ASSERT(!isOverlap(node->child[i]));
                }
            }
        }
        PLB_ASSERT(numCoupledChildren > 0);
    }
}

template <typename T>
ComputeQuadtreeBulks<T>::ComputeQuadtreeBulks(
    T dxFinest_, int maxLeafLevel_, Rect<T> const &fullDomain_, plint nx_, plint ny_) :
    dxFinest(dxFinest_), maxLeafLevel(maxLeafLevel_), fullDomain(fullDomain_), nx(nx_), ny(ny_)
{ }

template <typename T>
void ComputeQuadtreeBulks<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    // Bulks are computed only for the nodes to be allocated (leaves and overlaps).
    if (isAllocatable(node)) {
        Rect<T> const &rect = node->data->rect;
        Box2D &bulk = node->data->bulk;
        int level = node->level;

        T dx = dxFinest * (T)util::intTwoToThePower(maxLeafLevel - level);
        bulk.x0 = util::roundToInt((rect.x0() - fullDomain.x0()) / dx);
        bulk.x1 = bulk.x0 + nx - 1;
        bulk.y0 = util::roundToInt((rect.y0() - fullDomain.y0()) / dx);
        bulk.y1 = bulk.y0 + ny - 1;
    }
}

template <typename T>
AssignQuadtreeLeafAndOverlapIds<T>::AssignQuadtreeLeafAndOverlapIds() : blockId(0)
{ }

template <typename T>
void AssignQuadtreeLeafAndOverlapIds<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if (isAllocatable(node)) {
        node->data->blockId = blockId;
        blockId++;
    }
}

template <typename T>
AssignQuadtreeOverlapProcessIds<T>::AssignQuadtreeOverlapProcessIds(
    int level_, int numLevelsToGroupOverlaps_, QuadtreeProcessLoads &quadtreeProcessLoads_) :
    level(level_),
    numLevelsToGroupOverlaps(numLevelsToGroupOverlaps_),
    quadtreeProcessLoads(quadtreeProcessLoads_),
    singleProcessId(-1)
{
    PLB_ASSERT(level >= 0);
    PLB_ASSERT(numLevelsToGroupOverlaps >= 0);

    groupingLevel = level - numLevelsToGroupOverlaps;
    if (groupingLevel < 0) {
        singleProcessId = quadtreeProcessLoads.getProcessWithMinLoad();
    }
}

template <typename T>
void AssignQuadtreeOverlapProcessIds<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    if (groupingLevel < 0) {
        if (needsProcessId(node)) {
            node->data->processId = singleProcessId;
            quadtreeProcessLoads.addLoad(singleProcessId, level);
        }
    } else {
        if (node->level == groupingLevel) {
            singleProcessId = -1;
            assignProcessIdsPreOrder(node);
        }
    }
}

template <typename T>
bool AssignQuadtreeOverlapProcessIds<T>::needsProcessId(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;
    return (node->level == level && isOverlap(node) && node->data->processId < 0);
}

template <typename T>
void AssignQuadtreeOverlapProcessIds<T>::assignProcessIdsPreOrder(
    QuadtreeNode<QuadtreeData<T> > *root)
{
    // Top-Down processing: Start processing at the root.
    if (needsProcessId(root)) {
        if (singleProcessId < 0) {
            singleProcessId = quadtreeProcessLoads.getProcessWithMinLoad();
        }
        root->data->processId = singleProcessId;
        quadtreeProcessLoads.addLoad(singleProcessId, level);
    }
    for (int i = 0; i < 4; i++) {
        QuadtreeNode<QuadtreeData<T> > *child = root->child[i];
        if (child != 0 && child->level <= level) {
            assignProcessIdsPreOrder(child);
        }
    }
}

template <typename T>
EnforceQuadtreeProcessAssignmentConstraints<T>::EnforceQuadtreeProcessAssignmentConstraints(
    QuadtreeProcessLoads &quadtreeProcessLoads_) :
    quadtreeProcessLoads(quadtreeProcessLoads_)
{ }

template <typename T>
void EnforceQuadtreeProcessAssignmentConstraints<T>::operator()(
    QuadtreeNode<QuadtreeData<T> > *node)
{
    typedef QuadtreeTables QT;
    using namespace quadtreeDataUtil;

    if (isOverlap(node)) {
        PLB_ASSERT(node->data->processId >= 0);
        plint overlapProcessId = node->data->processId;

        /*
        std::vector<QuadtreeNode<QuadtreeData<T> >*> neighbors = gatherQuadtreeEqualNeighbors(node);
        for (int i = 0; i < (int) neighbors.size(); i++) {
            if (neighbors[i] != 0 && isAllocatableLeaf(neighbors[i])) {
                for (int j = 0; j < 8; j++) {
                    if (QT::adj(i, j) && isAllocatable(node->child[j])) {
                        plint& childProcessId = node->child[j]->data->processId;
                        PLB_ASSERT(childProcessId < 0 || childProcessId == overlapProcessId);
                        if (childProcessId < 0) {
                            childProcessId = overlapProcessId;
                            quadtreeProcessLoads.addLoad(childProcessId, node->child[j]->level);
                        }
                    }
                }
            }
        }
        */

        std::vector<QuadtreeNode<QuadtreeData<T> > *> neighbors =
            gatherQuadtreeEqualNeighbors(node);
        for (int i = 0; i < 4; i++) {
            plint &childProcessId = node->child[i]->data->processId;
            if (childProcessId < 0) {
                for (int j = 0; j < (int)neighbors.size(); j++) {
                    if (QT::adj(j, i) && neighbors[j] != 0 && isAllocatableLeaf(neighbors[j])
                        && isAllocatable(node->child[i]))
                    {
                        childProcessId = overlapProcessId;
                        quadtreeProcessLoads.addLoad(childProcessId, node->child[i]->level);
                        break;
                    }
                }
            } else {
                PLB_ASSERT(isOverlap(node->child[i]));
            }
        }
    }
}

template <typename T>
AssignQuadtreeLeafProcessIds<T>::AssignQuadtreeLeafProcessIds(
    int level_, int numLevelsToGroupBlocks_, bool strongGrouping_,
    QuadtreeProcessLoads &quadtreeProcessLoads_) :
    level(level_),
    numLevelsToGroupBlocks(numLevelsToGroupBlocks_),
    strongGrouping(strongGrouping_),
    quadtreeProcessLoads(quadtreeProcessLoads_),
    singleProcessId(-1)
{
    PLB_ASSERT(level >= 0);
    PLB_ASSERT(numLevelsToGroupBlocks >= 0);

    overlapLevel = (level > 0 ? level - 1 : 0);

    groupingLevel = level - numLevelsToGroupBlocks;
    if (groupingLevel < 0) {
        singleProcessId = quadtreeProcessLoads.getProcessWithMinLoad();
    }
}

template <typename T>
void AssignQuadtreeLeafProcessIds<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    if (groupingLevel < 0) {
        if (needsProcessId(node)) {
            node->data->processId = singleProcessId;
            quadtreeProcessLoads.addLoad(singleProcessId, level);
        }
    } else {
        if (node->level == groupingLevel) {
            singleProcessId = -1;
            if (strongGrouping) {
                // The single overlap processId determination is only possible
                // when the overlaps are grouped at a level greater than or
                // equal to numLevelsToGroupBlocks-1. If they are grouped at a
                // level less than numLevelsToGroupBlocks-1 then we are not
                // be able to find a single overlap processId here.
                determineSingleOverlapProcessIdPreOrder(node);
            }
            assignProcessIdsPreOrder(node);
        }
    }
}

template <typename T>
bool AssignQuadtreeLeafProcessIds<T>::needsProcessId(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;
    return (node->level == level && isAllocatableLeaf(node) && node->data->processId < 0);
}

template <typename T>
void AssignQuadtreeLeafProcessIds<T>::determineSingleOverlapProcessIdPreOrder(
    QuadtreeNode<QuadtreeData<T> > *root)
{
    using namespace quadtreeDataUtil;

    // Top-Down processing: Start processing at the root.
    if (isOverlap(root) && root->level == overlapLevel) {
        if (singleProcessId < 0) {
            singleProcessId = root->data->processId;
        } else {
            PLB_ASSERT(singleProcessId == root->data->processId);
        }
    }
    for (int i = 0; i < 4; i++) {
        QuadtreeNode<QuadtreeData<T> > *child = root->child[i];
        if (child != 0 && child->level <= overlapLevel) {
            determineSingleOverlapProcessIdPreOrder(child);
        }
    }
}

template <typename T>
void AssignQuadtreeLeafProcessIds<T>::assignProcessIdsPreOrder(QuadtreeNode<QuadtreeData<T> > *root)
{
    // Top-Down processing: Start processing at the root.
    if (needsProcessId(root)) {
        if (singleProcessId < 0) {
            singleProcessId = quadtreeProcessLoads.getProcessWithMinLoad();
        }
        root->data->processId = singleProcessId;
        quadtreeProcessLoads.addLoad(singleProcessId, level);
    }
    for (int i = 0; i < 4; i++) {
        QuadtreeNode<QuadtreeData<T> > *child = root->child[i];
        if (child != 0 && child->level <= level) {
            assignProcessIdsPreOrder(child);
        }
    }
}

template <typename T>
GatherQuadtreeRectsInLatticeUnits<T>::GatherQuadtreeRectsInLatticeUnits(
    bool gatherOverlaps_, int maxLeafLevel_, int whichLevel_, plint whichProcess_) :
    gatherOverlaps(gatherOverlaps_),
    maxLeafLevel(maxLeafLevel_),
    whichLevel(whichLevel_),
    whichProcess(whichProcess_)
{
    PLB_ASSERT(whichLevel <= maxLeafLevel);
}

template <typename T>
std::vector<Rect<T> > const &GatherQuadtreeRectsInLatticeUnits<T>::getRects() const
{
    return (rects);
}

template <typename T>
void GatherQuadtreeRectsInLatticeUnits<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if ((!gatherOverlaps && isAllocatableLeaf(node)) || (gatherOverlaps && isOverlap(node))) {
        if ((whichLevel < 0 || node->level == whichLevel)
            && (whichProcess < 0 || node->data->processId == whichProcess))
        {
            plint stretch = util::intTwoToThePower(maxLeafLevel - node->level);
            Box2D bulk = node->data->bulk.multiply(stretch);

            Array<T, 2> llc((T)bulk.x0, (T)bulk.y0);
            Array<T, 2> urc((T)bulk.x1, (T)bulk.y1);
            rects.push_back(Rect<T>(llc, urc));
        }
    }
}

template <typename T>
ComputeQuadtreeGridStatistics<T>::ComputeQuadtreeGridStatistics(
    int minLeafLevel_, int maxLeafLevel_, plint numProcesses_, plint numCellsPerBlock_) :
    minLeafLevel(minLeafLevel_),
    maxLeafLevel(maxLeafLevel_),
    numProcesses(numProcesses_),
    numCellsPerBlock(numCellsPerBlock_),
    totalLoad(0)
{
    numLeafBlocksOnLevel.resize(maxLeafLevel + 1, 0);
    numOverlapBlocksOnLevel.resize(maxLeafLevel + 1, 0);

    numBlocksOnLevelOnProcess.resize(maxLeafLevel + 1);
    for (int level = 0; level <= maxLeafLevel; level++) {
        numBlocksOnLevelOnProcess[level].resize(numProcesses, 0);
    }

    loadOnLevelOnProcess.resize(maxLeafLevel + 1);
    for (int level = 0; level <= maxLeafLevel; level++) {
        loadOnLevelOnProcess[level].resize(numProcesses, 0);
    }

    totalLoadOnLevel.resize(maxLeafLevel + 1, 0);
}

template <typename T>
plint ComputeQuadtreeGridStatistics<T>::getNumLeafBlocksOnLevel(int level) const
{
    PLB_ASSERT(level >= 0 && level <= maxLeafLevel);
    return (numLeafBlocksOnLevel[level]);
}

template <typename T>
plint ComputeQuadtreeGridStatistics<T>::getNumOverlapBlocksOnLevel(int level) const
{
    PLB_ASSERT(level >= 0 && level <= maxLeafLevel);
    return (numOverlapBlocksOnLevel[level]);
}

template <typename T>
plint ComputeQuadtreeGridStatistics<T>::getNumBlocksOnLevelOnProcess(
    int level, plint processId) const
{
    PLB_ASSERT(level >= 0 && level <= maxLeafLevel);
    PLB_ASSERT(processId >= 0 && processId < numProcesses);
    return (numBlocksOnLevelOnProcess[level][processId]);
}

template <typename T>
plint ComputeQuadtreeGridStatistics<T>::getNumBlocksOnProcess(plint processId) const
{
    PLB_ASSERT(processId >= 0 && processId < numProcesses);
    plint numBlocksOnProcess = 0;
    for (int level = 0; level <= maxLeafLevel; level++) {
        numBlocksOnProcess += numBlocksOnLevelOnProcess[level][processId];
    }
    return (numBlocksOnProcess);
}

template <typename T>
T ComputeQuadtreeGridStatistics<T>::getRelativeLoadOnLevelOnProcess(
    int level, plint processId) const
{
    PLB_ASSERT(level >= 0 && level <= maxLeafLevel);
    PLB_ASSERT(processId >= 0 && processId < numProcesses);
    if (totalLoadOnLevel[level] != 0) {
        return (
            (T)numProcesses * (T)loadOnLevelOnProcess[level][processId]
            / (T)totalLoadOnLevel[level]);
    } else {
        return (1);
    }
}

template <typename T>
T ComputeQuadtreeGridStatistics<T>::getRelativeLoadOnProcess(plint processId) const
{
    PLB_ASSERT(processId >= 0 && processId < numProcesses);
    plint totalLoadOnProcess = 0;
    for (int level = 0; level <= maxLeafLevel; level++) {
        totalLoadOnProcess += loadOnLevelOnProcess[level][processId];
    }
    return ((T)numProcesses * (T)totalLoadOnProcess / (T)totalLoad);
}

template <typename T>
T ComputeQuadtreeGridStatistics<T>::getStandardDeviationOfRelativeLoadOnLevel(int level) const
{
    T sigma = 0.0;
    for (plint iProcess = 0; iProcess < numProcesses; iProcess++) {
        sigma += util::sqr(getRelativeLoadOnLevelOnProcess(level, iProcess) - (T)1);
    }
    sigma = std::sqrt(sigma / (T)numProcesses);
    return (sigma);
}

template <typename T>
T ComputeQuadtreeGridStatistics<T>::getStandardDeviationOfRelativeLoad() const
{
    T sigma = 0.0;
    for (plint iProcess = 0; iProcess < numProcesses; iProcess++) {
        sigma += util::sqr(getRelativeLoadOnProcess(iProcess) - (T)1);
    }
    sigma = std::sqrt(sigma / (T)numProcesses);
    return (sigma);
}

template <typename T>
T ComputeQuadtreeGridStatistics<T>::getRangeOfRelativeLoadOnLevel(int level) const
{
    PLB_ASSERT(level >= 0 && level <= maxLeafLevel);
    if (totalLoadOnLevel[level] == 0) {
        return (0);
    }

    plint minLoad = std::numeric_limits<plint>::max();
    plint maxLoad = 0;
    for (plint iProcess = 0; iProcess < numProcesses; iProcess++) {
        plint load = loadOnLevelOnProcess[level][iProcess];
        if (load < minLoad) {
            minLoad = load;
        }
        if (load > maxLoad) {
            maxLoad = load;
        }
    }
    T range = (T)numProcesses * (T)(maxLoad - minLoad) / (T)totalLoadOnLevel[level];
    return (range);
}

template <typename T>
T ComputeQuadtreeGridStatistics<T>::getRangeOfRelativeLoad() const
{
    plint minLoad = std::numeric_limits<plint>::max();
    plint maxLoad = 0;
    for (plint iProcess = 0; iProcess < numProcesses; iProcess++) {
        plint load = 0;
        for (int level = 0; level <= maxLeafLevel; level++) {
            load += loadOnLevelOnProcess[level][iProcess];
        }
        if (load < minLoad) {
            minLoad = load;
        }
        if (load > maxLoad) {
            maxLoad = load;
        }
    }
    T range = (T)numProcesses * (T)(maxLoad - minLoad) / (T)totalLoad;
    return (range);
}

template <typename T>
void ComputeQuadtreeGridStatistics<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    using namespace quadtreeDataUtil;

    if (isAllocatableLeaf(node)) {
        numLeafBlocksOnLevel[node->level]++;
        numBlocksOnLevelOnProcess[node->level][node->data->processId]++;

        plint blockLoad = numCellsPerBlock * util::intTwoToThePower(node->level - minLeafLevel);
        loadOnLevelOnProcess[node->level][node->data->processId] += blockLoad;

        totalLoadOnLevel[node->level] += blockLoad;
        totalLoad += blockLoad;
    } else if (isOverlap(node)) {
        numOverlapBlocksOnLevel[node->level]++;
        numBlocksOnLevelOnProcess[node->level][node->data->processId]++;

        plint blockLoad = numCellsPerBlock * util::intTwoToThePower(node->level - minLeafLevel);
        loadOnLevelOnProcess[node->level][node->data->processId] += blockLoad;

        totalLoadOnLevel[node->level] += blockLoad;
        totalLoad += blockLoad;
    }
}

template <typename T>
ConstructQuadtreeGridStructure<T>::ConstructQuadtreeGridStructure(
    QuadtreeGridStructure &quadtreeGridStructure_, int minLeafLevel_) :
    quadtreeGridStructure(quadtreeGridStructure_), minLeafLevel(minLeafLevel_)
{ }

template <typename T>
void ConstructQuadtreeGridStructure<T>::operator()(QuadtreeNode<QuadtreeData<T> > *node)
{
    typedef QuadtreeTables QT;
    using namespace quadtreeDataUtil;

    if (isAllocatable(node)) {
        bool isOverlap = node->data->isOverlap;

        plint blockId = node->data->blockId;
        Box2D const &bulk = node->data->bulk;
        plint level = node->level - minLeafLevel;
        plint processId = node->data->processId;
        quadtreeGridStructure.addBlock(blockId, bulk, level, processId, isOverlap);

        // Set the connectivity only for the non-overlapping nodes.
        if (!isOverlap) {
            std::vector<QuadtreeNode<QuadtreeData<T> > *> neighbors =
                gatherQuadtreeGreaterEqualNeighbors(node);
            PLB_ASSERT(neighbors.size() == 8);
            Array<plint, 8> neighborLeafIds;
            for (int i = 0; i < 8; i++) {
                if (neighbors[i] == 0) {
                    neighborLeafIds[i] = QT::border();  // The node is touching the boundary.
                } else {
                    if (neighbors[i]->isLeaf) {
                        if (neighbors[i]->data->allocate) {
                            neighborLeafIds[i] = neighbors[i]->data->blockId;
                        } else {
                            neighborLeafIds[i] = QT::undef();
                        }
                    } else {
                        neighborLeafIds[i] =
                            QT::smaller();  // The node is touching a finer level of refinement.
                    }
                }
            }
            quadtreeGridStructure.addNeighborBlockIds(blockId, neighborLeafIds);
        }
    }
}

template <typename T>
QuadtreeGridGenerator<T>::QuadtreeGridGenerator(std::string xmlFileName) :
    outS(&pcout), errS(&pcerr)
{
    abortIfCannotOpenFileForReading(xmlFileName);
    XMLreader document(xmlFileName);

    Array<T, 2> x, y;
    document["simulationDomain"]["x"].read<T, 2>(x);
    plbIOError(util::lessEqual(x[1], x[0]), "The x-extent of the simulation domain is wrong.");
    document["simulationDomain"]["y"].read<T, 2>(y);
    plbIOError(util::lessEqual(y[1], y[0]), "The y-extent of the simulation domain is wrong.");

    fullDomain = Rect<T>(x[0], x[1], y[0], y[1]);

    document["gridDensityFunctionFile"].read(gridDensityFunctionFile);

    xPeriodic = false;
    try {
        document["xPeriodic"].read(xPeriodic);
    } catch (PlbIOException &exception) {
    }

    yPeriodic = false;
    try {
        document["yPeriodic"].read(yPeriodic);
    } catch (PlbIOException &exception) {
    }

    gridDensityScaleFactor = (T)1;
    try {
        document["gridDensityScaleFactor"].read(gridDensityScaleFactor);
        plbIOError(
            util::lessEqual(gridDensityScaleFactor, (T)0),
            "The grid density scale factor must be greater than 0.");
    } catch (PlbIOException &exception) {
    }

    document["minLevel"].read(minLeafLevel);
    plbIOError(minLeafLevel < 0, "The minimum grid level must be non-negative.");
    document["maxLevel"].read(maxLeafLevel);
    plbIOError(
        maxLeafLevel < minLeafLevel,
        "The maximum grid level must be greater than or equal to the minimum grid level.");

    useSamples = false;
    try {
        document["useSamples"].read(useSamples);
    } catch (PlbIOException &exception) {
    }

    numSamples = -1;
    if (useSamples) {
        try {
            document["numSamples"].read(numSamples);
        } catch (PlbIOException &exception) {
        }
    }

    maxIter = 100;
    try {
        document["maxIter"].read(maxIter);
        plbIOError(maxIter < 0, "The maximum number of iterations must be non-negative.");
    } catch (PlbIOException &exception) {
    }

    removeBlocks = true;
    try {
        document["removeBlocks"].read(removeBlocks);
    } catch (PlbIOException &exception) {
    }

    document["n"].read(n);
    plbIOError(
        !(n % 2 == 0 && n >= 6),
        "The block size (n) must be an even positive integer greater than 5.");
    document["numProcesses"].read(numProcesses);
    plbIOError(numProcesses <= 0, "The number of processes must be greater than 0.");

    fineToCoarse = true;
    try {
        document["fineToCoarse"].read(fineToCoarse);
    } catch (PlbIOException &exception) {
    }

    numLevelsToGroupBlocks = 0;
    try {
        document["numLevelsToGroupBlocks"].read(numLevelsToGroupBlocks);
    } catch (PlbIOException &exception) {
    }
    plbIOError(
        numLevelsToGroupBlocks < 0, "The number of levels to group blocks must be non-negative.");

    // We have taken the decision that the overlaps are grouped by default
    // in a level one less that the grouping level of the leaf blocks.
    numLevelsToGroupOverlaps = (numLevelsToGroupBlocks > 0 ? numLevelsToGroupBlocks - 1 : 0);
    try {
        document["numLevelsToGroupOverlaps"].read(numLevelsToGroupOverlaps);
    } catch (PlbIOException &exception) {
    }
    plbIOError(
        numLevelsToGroupOverlaps < 0,
        "The number of levels to group overlaps must be non-negative.");

    strongGrouping = false;
    try {
        document["strongGrouping"].read(strongGrouping);
    } catch (PlbIOException &exception) {
    }

    // The strong grouping (single overlap processId determination) is only
    // possible when the overlaps are grouped at a level greater than or equal to
    // numLevelsToGroupBlocks-1. If they are grouped at a level less than
    // numLevelsToGroupBlocks-1 then we are able to achieve strong coupling
    // with its current meaning.
    if (numLevelsToGroupOverlaps < numLevelsToGroupBlocks - 1) {
        strongGrouping = false;
    }

    outDir = "./";
    try {
        document["output"]["directory"].read(outDir);
        if (outDir[outDir.size() - 1] != '/') {
            outDir += '/';
        }
        abortIfCannotCreateFileInDir(outDir, "plb-checkfile.txt");
    } catch (PlbIOException &exception) {
    }

    verbose = true;
    try {
        document["output"]["verbose"].read(verbose);
    } catch (PlbIOException &exception) {
    }

    stlOutput = true;
    try {
        document["output"]["stlOutput"].read(stlOutput);
    } catch (PlbIOException &exception) {
    }

    stlBaseName = "quadtree";
    if (stlOutput) {
        try {
            document["output"]["stlBaseName"].read(stlBaseName);
        } catch (PlbIOException &exception) {
        }
    }
}

template <typename T>
QuadtreeGridGenerator<T>::QuadtreeGridGenerator(
    Rect<T> const &fullDomain_, std::string gridDensityFunctionFile_, int minLeafLevel_,
    int maxLeafLevel_, plint n_, plint numProcesses_, bool xPeriodic_, bool yPeriodic_,
    T gridDensityScaleFactor_, bool useSamples_, plint numSamples_, plint maxIter_,
    bool removeBlocks_, bool fineToCoarse_, int numLevelsToGroupBlocks_,
    int numLevelsToGroupOverlaps_, bool strongGrouping_, std::string outDir_, bool verbose_,
    bool stlOutput_, std::string stlBaseName_) :
    fullDomain(fullDomain_),
    gridDensityFunctionFile(gridDensityFunctionFile_),
    xPeriodic(xPeriodic_),
    yPeriodic(yPeriodic_),
    gridDensityScaleFactor(gridDensityScaleFactor_),
    minLeafLevel(minLeafLevel_),
    maxLeafLevel(maxLeafLevel_),
    useSamples(useSamples_),
    numSamples(numSamples_),
    maxIter(maxIter_),
    removeBlocks(removeBlocks_),
    n(n_),
    numProcesses(numProcesses_),
    fineToCoarse(fineToCoarse_),
    numLevelsToGroupBlocks(numLevelsToGroupBlocks_),
    numLevelsToGroupOverlaps(numLevelsToGroupOverlaps_),
    strongGrouping(strongGrouping_),
    outDir(outDir_),
    verbose(verbose_),
    stlOutput(stlOutput_),
    stlBaseName(stlBaseName_),
    outS(&pcout),
    errS(&pcerr)
{
    plbIOError(
        util::lessEqual(fullDomain.x1(), fullDomain.x0()),
        "The x-extent of the simulation domain is wrong.");
    plbIOError(
        util::lessEqual(fullDomain.y1(), fullDomain.y0()),
        "The y-extent of the simulation domain is wrong.");
    plbIOError(
        util::lessEqual(gridDensityScaleFactor, (T)0),
        "The grid density scale factor must be greater than 0.");
    plbIOError(minLeafLevel < 0, "The minimum grid level must be non-negative.");
    plbIOError(
        maxLeafLevel < minLeafLevel,
        "The maximum grid level must be greater than or equal to the minimum grid level.");
    plbIOError(maxIter < 0, "The maximum number of iterations must be non-negative.");
    plbIOError(
        !(n % 2 == 0 && n >= 6),
        "The block size (n) must be an even positive integer greater than 5.");
    plbIOError(numProcesses <= 0, "The number of processes must be greater than 0.");
    plbIOError(
        numLevelsToGroupBlocks < 0, "The number of levels to group blocks must be non-negative.");

    if (numLevelsToGroupOverlaps < 0) {
        // We have taken the decision that the overlaps are grouped by default
        // in a level one less that the grouping level of the leaf blocks.
        numLevelsToGroupOverlaps = (numLevelsToGroupBlocks > 0 ? numLevelsToGroupBlocks - 1 : 0);
    }

    // The strong grouping (single overlap processId determination) is only
    // possible when the overlaps are grouped at a level greater than or equal to
    // numLevelsToGroupBlocks-1. If they are grouped at a level less than
    // numLevelsToGroupBlocks-1 then we are able to achieve strong coupling
    // with its current meaning.
    if (numLevelsToGroupOverlaps < numLevelsToGroupBlocks - 1) {
        strongGrouping = false;
    }
}

template <typename T>
QuadtreeGridStructure QuadtreeGridGenerator<T>::generateQuadtreeGridStructure()
{
    using namespace quadtreeDataUtil;

    if (verbose) {
        (*outS) << "=============================" << std::endl;
        (*outS) << "Palabos Quadtree Grid Generator" << std::endl;
        (*outS) << "=============================" << std::endl;
        (*outS) << std::endl;
    }

    // Quadtree initialization.

    if (verbose) {
        (*outS) << "Creating the quadtree data structure... " << std::flush;
    }
    QuadtreeData<T> *rootQuadtreeData = new QuadtreeData<T>(fullDomain);
    QuadtreeNode<QuadtreeData<T> > *root = new QuadtreeNode<QuadtreeData<T> >(0, rootQuadtreeData);
    if (verbose) {
        (*outS) << "done." << std::endl;
        (*outS) << std::endl;
    }

    // Quadtree refinement.

    if (verbose) {
        (*outS) << "Refining the quadtree." << std::endl;
    }
    bool boundFromBelow = true;  // In the beginning we act like grid density is positive, and all
                                 // blocks are allocated.
    GridDensityFunction<T> *boundedGridDensityFunction =
        new GridDensityFunction<T>(gridDensityFunctionFile, boundFromBelow);
    bool gridDensityHasNegativeValues = boundedGridDensityFunction->hasNegativeValues();
    RefineQuadtree<T> refineQuadtree(
        *boundedGridDensityFunction, gridDensityScaleFactor, minLeafLevel, maxLeafLevel, useSamples,
        numSamples);
    int iter = 0;
    do {
        if (verbose) {
            (*outS) << "    Quadtree refinement iteration: " << iter << std::endl;
        }
        refineQuadtree.reset();
        processQuadtreePostOrder(root, refineQuadtree);
        iter++;
    } while (refineQuadtree.refinedQuadtree() && iter < maxIter);

    if (refineQuadtree.refinedQuadtree()) {
        (*errS) << std::endl;
        (*errS) << "Quadtree refinement failed after: " << maxIter << " iterations." << std::endl;
        exit(1);
    }
    if (verbose) {
        (*outS) << std::endl;
    }

    delete boundedGridDensityFunction;
    boundedGridDensityFunction = 0;

    CountQuadtreeLeafNodes<T> countQuadtreeLeafNodes;
    if (verbose) {
        processQuadtreePostOrder(root, countQuadtreeLeafNodes);
        (*outS) << "Number of leaf nodes before calibration: "
                << countQuadtreeLeafNodes.getNumLeafNodes() << std::endl;
        (*outS) << std::endl;
    }

    GatherQuadtreeLeafRects<T> gatherQuadtreeLeafRects;
    TriangleSet<T> *triangleSet = 0;
    if (stlOutput) {
        if (verbose) {
            (*outS) << "Saving the quadtree before calibration... " << std::flush;
        }
        processQuadtreePostOrder(root, gatherQuadtreeLeafRects);
        TriangleSet<T> *triangleSet = new TriangleSet<T>(DBL);
        for (plint iRect = 0; iRect < (plint)gatherQuadtreeLeafRects.getRects().size(); iRect++) {
            Rect<T> rect = gatherQuadtreeLeafRects.getRects()[iRect];
            Array<T, 2> lowerLeftCorner = rect.lowerLeftCorner;
            Array<T, 2> upperRightCorner = rect.upperRightCorner;
            Array<T, 3> pos;
            pos[0] = lowerLeftCorner[0];
            pos[1] = lowerLeftCorner[1];
            pos[2] = 0;
            T lx = upperRightCorner[0] - lowerLeftCorner[0];
            T ly = upperRightCorner[1] - lowerLeftCorner[1];
            TriangleSet<T> rectSet = constructRectangle<T>(lx, ly, 2, 2);
            rectSet.translate(pos);
            triangleSet->append(rectSet);
        }
        triangleSet->writeBinarySTL(outDir + stlBaseName + "_before_calibration.stl");
        delete triangleSet;
        triangleSet = 0;
        if (verbose) {
            (*outS) << "done." << std::endl;
            (*outS) << std::endl;
        }
    }

    // Quadtree calibration (two adjacent tree levels must not differ by more than 1).

    if (verbose) {
        (*outS) << "Calibrating the quadtree." << std::endl;
    }
    CalibrateQuadtree<T> calibrateQuadtree;
    QuadtreePeriodicExtension<QuadtreeData<T> > *quadtreePeriodicExtension =
        new QuadtreePeriodicExtension<QuadtreeData<T> >(root, xPeriodic, yPeriodic);
    root = quadtreePeriodicExtension->get();
    iter = 0;
    do {
        if (verbose) {
            (*outS) << "    Quadtree calibration iteration: " << iter << std::endl;
        }
        calibrateQuadtree.reset();
        processQuadtreePostOrder(root, calibrateQuadtree);
        iter++;
    } while (calibrateQuadtree.calibratedQuadtree() && iter < maxIter);
    root = quadtreePeriodicExtension->release();
    delete quadtreePeriodicExtension;
    quadtreePeriodicExtension = 0;

    if (calibrateQuadtree.calibratedQuadtree()) {
        (*errS) << std::endl;
        (*errS) << "Quadtree calibration failed after: " << maxIter << " iterations." << std::endl;
        exit(1);
    }
    if (verbose) {
        (*outS) << std::endl;
    }

    if (verbose) {
        countQuadtreeLeafNodes.reset();
        processQuadtreePostOrder(root, countQuadtreeLeafNodes);
        (*outS) << "Number of leaf nodes after calibration: "
                << countQuadtreeLeafNodes.getNumLeafNodes() << std::endl;
        (*outS) << std::endl;
    }

    int newMinLeafLevel = std::numeric_limits<int>::max();
    int newMaxLeafLevel = -1;
    getAllocatedMinMaxQuadtreeLeafNodeLevels(root, newMinLeafLevel, newMaxLeafLevel);
    if (verbose) {
        (*outS) << "Minimum leaf level: " << newMinLeafLevel << std::endl;
        (*outS) << "Maximum leaf level: " << newMaxLeafLevel << std::endl;
        (*outS) << std::endl;
    }

    minLeafLevel = newMinLeafLevel;
    maxLeafLevel = newMaxLeafLevel;

    if (stlOutput) {
        if (verbose) {
            (*outS) << "Saving the quadtree after calibration... " << std::flush;
        }
        triangleSet = new TriangleSet<T>(DBL);
        gatherQuadtreeLeafRects.reset();
        processQuadtreePostOrder(root, gatherQuadtreeLeafRects);
        for (plint iRect = 0; iRect < (plint)gatherQuadtreeLeafRects.getRects().size(); iRect++) {
            Rect<T> rect = gatherQuadtreeLeafRects.getRects()[iRect];
            Array<T, 2> lowerLeftCorner = rect.lowerLeftCorner;
            Array<T, 2> upperRightCorner = rect.upperRightCorner;
            Array<T, 3> pos;
            pos[0] = lowerLeftCorner[0];
            pos[1] = lowerLeftCorner[1];
            pos[2] = 0;
            T lx = upperRightCorner[0] - lowerLeftCorner[0];
            T ly = upperRightCorner[1] - lowerLeftCorner[1];
            TriangleSet<T> rectSet = constructRectangle<T>(lx, ly, 2, 2);
            rectSet.translate(pos);
            triangleSet->append(rectSet);
        }
        triangleSet->writeBinarySTL(outDir + stlBaseName + "_after_calibration.stl");
        delete triangleSet;
        triangleSet = 0;
        if (verbose) {
            (*outS) << "done." << std::endl;
            (*outS) << std::endl;
        }
    }

    // Quadtree node removal based on negative grid density values.

    if (gridDensityHasNegativeValues && removeBlocks) {
        if (verbose) {
            (*outS) << "Removing quadtree nodes based on negative grid density values."
                    << std::endl;
        }
        bool boundFromBelow = false;  // Now we want to retain negative values.
        GridDensityFunction<T> *gridDensityFunction =
            new GridDensityFunction<T>(gridDensityFunctionFile, boundFromBelow);
        DeallocateQuadtreeLeafNodes<T> deallocateQuadtreeLeafNodes(
            *gridDensityFunction, maxLeafLevel, useSamples, numSamples);
        processQuadtreePostOrder(root, deallocateQuadtreeLeafNodes);
        if (verbose) {
            (*outS) << std::endl;
        }

        delete gridDensityFunction;
        gridDensityFunction = 0;

        if (verbose) {
            countQuadtreeLeafNodes.reset();
            processQuadtreePostOrder(root, countQuadtreeLeafNodes);
            (*outS) << "Number of leaf nodes after node removal: "
                    << countQuadtreeLeafNodes.getNumLeafNodes() << std::endl;
            (*outS) << std::endl;
        }

        int newMinLeafLevel = std::numeric_limits<int>::max();
        int newMaxLeafLevel = -1;
        getAllocatedMinMaxQuadtreeLeafNodeLevels(root, newMinLeafLevel, newMaxLeafLevel);
        if (verbose) {
            (*outS) << "Minimum leaf level: " << newMinLeafLevel << std::endl;
            (*outS) << "Maximum leaf level: " << newMaxLeafLevel << std::endl;
            (*outS) << std::endl;
        }

        minLeafLevel = newMinLeafLevel;
        maxLeafLevel = newMaxLeafLevel;

        if (stlOutput) {
            if (verbose) {
                (*outS) << "Saving the quadtree after node removal... " << std::flush;
            }
            triangleSet = new TriangleSet<T>(DBL);
            gatherQuadtreeLeafRects.reset();
            processQuadtreePostOrder(root, gatherQuadtreeLeafRects);
            for (plint iRect = 0; iRect < (plint)gatherQuadtreeLeafRects.getRects().size(); iRect++)
            {
                Rect<T> rect = gatherQuadtreeLeafRects.getRects()[iRect];
                Array<T, 2> lowerLeftCorner = rect.lowerLeftCorner;
                Array<T, 2> upperRightCorner = rect.upperRightCorner;
                Array<T, 3> pos;
                pos[0] = lowerLeftCorner[0];
                pos[1] = lowerLeftCorner[1];
                pos[2] = 0;
                T lx = upperRightCorner[0] - lowerLeftCorner[0];
                T ly = upperRightCorner[1] - lowerLeftCorner[1];
                TriangleSet<T> rectSet = constructRectangle<T>(lx, ly, 2, 2);
                rectSet.translate(pos);
                triangleSet->append(rectSet);
            }
            triangleSet->writeBinarySTL(outDir + stlBaseName + "_after_node_removal.stl");
            delete triangleSet;
            triangleSet = 0;
            if (verbose) {
                (*outS) << "done." << std::endl;
                (*outS) << std::endl;
            }
        }
    }

    // From physical to lattice units.

    if (verbose) {
        (*outS) << "Passing to lattice units... " << std::flush;
    }

    T Lx = fullDomain.x1() - fullDomain.x0();
    T Ly = fullDomain.y1() - fullDomain.y0();

    T Lmin = std::min(Lx, Ly);

    T lx = Lx / (T)util::intTwoToThePower(maxLeafLevel);
    T ly = Ly / (T)util::intTwoToThePower(maxLeafLevel);

    T lmin = Lmin / (T)util::intTwoToThePower(maxLeafLevel);

    dxFinest = lmin / (T)n;
    T eps = (T)0.01 * dxFinest;

    T floatNx = (T)n * lx / lmin;
    plint intNx = util::roundToInt(floatNx);
    T diffNx = std::fabs(floatNx - (T)intNx);
    bool problemWithX = !util::isZero(diffNx, eps) || intNx % 2 != 0;

    T floatNy = (T)n * ly / lmin;
    plint intNy = util::roundToInt(floatNy);
    T diffNy = std::fabs(floatNy - (T)intNy);
    bool problemWithY = !util::isZero(diffNy, eps) || intNy % 2 != 0;

    if (problemWithX || problemWithY) {
        if (verbose) {
            (*errS) << std::endl;
            (*errS) << std::endl;
            (*errS)
                << "The Quadtree grid cannot be constructed: Problem with the simulation domain "
                   "and the block size."
                << std::endl;
            (*errS) << "    Current n (block size): " << n << std::endl;
            if (problemWithX) {
                plint newIntNx = intNx;
                if (newIntNx % 2 != 0) {
                    newIntNx++;
                }
                T newLx = (T)newIntNx * Lmin / (T)n;
                (*errS)
                    << "    Current Lx (length of the simulation domain in the x-axis direction): "
                    << Lx << std::endl;
                (*errS) << "    Use, for example: Lx = " << newLx << std::endl;
            }
            if (problemWithY) {
                plint newIntNy = intNy;
                if (newIntNy % 2 != 0) {
                    newIntNy++;
                }
                T newLy = (T)newIntNy * Lmin / (T)n;
                (*errS)
                    << "    Current Ly (length of the simulation domain in the y-axis direction): "
                    << Ly << std::endl;
                (*errS) << "    Use, for example: Ly = " << newLy << std::endl;
            }
        } else {
            (*errS) << std::endl;
            (*errS) << std::endl;
            (*errS)
                << "The Quadtree grid cannot be constructed: Problem with the simulation domain "
                   "and the block size."
                << std::endl;
        }

        exit(1);
    }

    nx = intNx;
    ny = intNy;

    if (verbose) {
        (*outS) << "done." << std::endl;
    }

    // Find and tag the overlaps (first we touch all nodes of the tree to optimize).

    if (verbose) {
        (*outS) << "Defining overlaps... " << std::flush;
    }
    TouchAllQuadtreeNodes<T> touchAllQuadtreeNodes;
    processQuadtreePostOrder(root, touchAllQuadtreeNodes);

    AssignQuadtreeOverlapNodes<T> assignQuadtreeOverlapNodes;
    quadtreePeriodicExtension =
        new QuadtreePeriodicExtension<QuadtreeData<T> >(root, xPeriodic, yPeriodic);
    root = quadtreePeriodicExtension->get();
    processQuadtreePostOrder(root, assignQuadtreeOverlapNodes);
    root = quadtreePeriodicExtension->release();
    delete quadtreePeriodicExtension;
    quadtreePeriodicExtension = 0;

    CheckQuadtreeOverlapNodes<T> checkQuadtreeOverlapNodes;
    quadtreePeriodicExtension =
        new QuadtreePeriodicExtension<QuadtreeData<T> >(root, xPeriodic, yPeriodic);
    root = quadtreePeriodicExtension->get();
    processQuadtreePreOrder(root, checkQuadtreeOverlapNodes);
    root = quadtreePeriodicExtension->release();
    delete quadtreePeriodicExtension;
    quadtreePeriodicExtension = 0;
    if (verbose) {
        (*outS) << "done." << std::endl;
    }

    // Compute bulks for nodes to be allocated.

    if (verbose) {
        (*outS) << "Computing bulks... " << std::flush;
    }
    ComputeQuadtreeBulks<T> computeQuadtreeBulks(dxFinest, maxLeafLevel, fullDomain, nx, ny);
    processQuadtreePostOrder(root, computeQuadtreeBulks);
    if (verbose) {
        (*outS) << "done." << std::endl;
    }

    // Assign leaf and overlap node ids.

    if (verbose) {
        (*outS) << "Assigning block ids... " << std::flush;
    }
    AssignQuadtreeLeafAndOverlapIds<T> assignQuadtreeLeafAndOverlapIds;
    processQuadtreePostOrder(root, assignQuadtreeLeafAndOverlapIds);
    if (verbose) {
        (*outS) << "done." << std::endl;
    }

    // Assign process ids.

    plint numCellsPerBlock = nx * ny;

    QuadtreeProcessLoads quadtreeProcessLoads(numProcesses, numCellsPerBlock, minLeafLevel);

    std::string directionPhrase =
        (fineToCoarse ? "from fine to coarse levels" : "from coarse to fine levels");

    int numBlocksPerGroup = std::pow(4, numLevelsToGroupOverlaps);
    std::string blockWord = (numBlocksPerGroup == 1 ? "block" : "blocks");

    if (verbose) {
        (*outS) << "Assigning overlap process ids " << directionPhrase << ", in groups of "
                << numBlocksPerGroup << " " << blockWord << "... " << std::flush;
    }
    if (fineToCoarse) {
        for (int level = maxLeafLevel - 1; level >= minLeafLevel; level--) {
            AssignQuadtreeOverlapProcessIds<T> assignQuadtreeOverlapProcessIds(
                level, numLevelsToGroupOverlaps, quadtreeProcessLoads);
            processQuadtreePreOrder(root, assignQuadtreeOverlapProcessIds);
        }
    } else {
        for (int level = minLeafLevel; level < maxLeafLevel; level++) {
            AssignQuadtreeOverlapProcessIds<T> assignQuadtreeOverlapProcessIds(
                level, numLevelsToGroupOverlaps, quadtreeProcessLoads);
            processQuadtreePreOrder(root, assignQuadtreeOverlapProcessIds);
        }
    }
    if (verbose) {
        (*outS) << "done." << std::endl;
    }

    if (verbose) {
        (*outS) << "Enforcing process assignment constraints... " << std::flush;
    }
    EnforceQuadtreeProcessAssignmentConstraints<T> enforceQuadtreeProcessAssignmentConstraints(
        quadtreeProcessLoads);
    quadtreePeriodicExtension =
        new QuadtreePeriodicExtension<QuadtreeData<T> >(root, xPeriodic, yPeriodic);
    root = quadtreePeriodicExtension->get();
    processQuadtreePreOrder(root, enforceQuadtreeProcessAssignmentConstraints);
    root = quadtreePeriodicExtension->release();
    delete quadtreePeriodicExtension;
    quadtreePeriodicExtension = 0;
    if (verbose) {
        (*outS) << "done." << std::endl;
    }

    numBlocksPerGroup = std::pow(4, numLevelsToGroupBlocks);
    blockWord = (numBlocksPerGroup == 1 ? "block" : "blocks");

    if (verbose) {
        (*outS) << "Assigning normal block process ids " << directionPhrase << ", in groups of "
                << numBlocksPerGroup << " " << blockWord << "... " << std::flush;
    }
    if (fineToCoarse) {
        for (int level = maxLeafLevel; level >= minLeafLevel; level--) {
            AssignQuadtreeLeafProcessIds<T> assignLeafLeafProcessIds(
                level, numLevelsToGroupBlocks, strongGrouping, quadtreeProcessLoads);
            processQuadtreePreOrder(root, assignLeafLeafProcessIds);
        }
    } else {
        for (int level = minLeafLevel; level <= maxLeafLevel; level++) {
            AssignQuadtreeLeafProcessIds<T> assignLeafLeafProcessIds(
                level, numLevelsToGroupBlocks, strongGrouping, quadtreeProcessLoads);
            processQuadtreePreOrder(root, assignLeafLeafProcessIds);
        }
    }
    if (verbose) {
        (*outS) << "done." << std::endl;
    }

    // Visualize the leaf and overlap bulks in the finest grid level lattice units.

    if (stlOutput) {
        if (verbose) {
            (*outS) << "Saving the grid in lattice units... " << std::flush;
        }
        bool gatherOverlaps = false;  // We are interested in leaf nodes at the moment.
        int whichLevel = -1;          // All levels.
        plint whichProcess = -1;      // All processes.
        GatherQuadtreeRectsInLatticeUnits<T> gatherQuadtreeRectsInLatticeUnits(
            gatherOverlaps, maxLeafLevel, whichLevel, whichProcess);
        processQuadtreePostOrder(root, gatherQuadtreeRectsInLatticeUnits);
        bool highResolution = false;
        triangleSet = new TriangleSet<T>(DBL);
        for (plint iRect = 0; iRect < (plint)gatherQuadtreeRectsInLatticeUnits.getRects().size();
             iRect++) {
            Rect<T> rect = gatherQuadtreeRectsInLatticeUnits.getRects()[iRect];
            Array<T, 2> lowerLeftCorner = rect.lowerLeftCorner;
            Array<T, 2> upperRightCorner = rect.upperRightCorner;
            Array<T, 3> pos;
            pos[0] = lowerLeftCorner[0];
            pos[1] = lowerLeftCorner[1];
            pos[2] = 0;
            T llx = upperRightCorner[0] - lowerLeftCorner[0];
            T lly = upperRightCorner[1] - lowerLeftCorner[1];
            plint nnx = highResolution ? nx : 2;
            plint nny = highResolution ? ny : 2;
            TriangleSet<T> rectSet = constructRectangle<T>(llx, lly, nnx, nny);
            rectSet.translate(pos);
            triangleSet->append(rectSet);
        }
        triangleSet->writeBinarySTL(outDir + stlBaseName + "_in_finest_lattice_units.stl");
        delete triangleSet;
        triangleSet = 0;

        highResolution = false;
        for (plint iProcess = 0; iProcess < numProcesses; iProcess++) {
            bool gatherOverlaps = false;  // We are interested in leaf nodes at the moment.
            int whichLevel = -1;          // All levels.
            plint whichProcess = iProcess;
            GatherQuadtreeRectsInLatticeUnits<T> gatherQuadtreeRectsInLatticeUnits(
                gatherOverlaps, maxLeafLevel, whichLevel, whichProcess);
            processQuadtreePostOrder(root, gatherQuadtreeRectsInLatticeUnits);

            triangleSet = new TriangleSet<T>(DBL);
            for (plint iRect = 0;
                 iRect < (plint)gatherQuadtreeRectsInLatticeUnits.getRects().size(); iRect++) {
                Rect<T> rect = gatherQuadtreeRectsInLatticeUnits.getRects()[iRect];
                Array<T, 2> lowerLeftCorner = rect.lowerLeftCorner;
                Array<T, 2> upperRightCorner = rect.upperRightCorner;
                Array<T, 3> pos;
                pos[0] = lowerLeftCorner[0];
                pos[1] = lowerLeftCorner[1];
                pos[2] = 0;
                T llx = upperRightCorner[0] - lowerLeftCorner[0];
                T lly = upperRightCorner[1] - lowerLeftCorner[1];
                plint nnx = highResolution ? nx : 2;
                plint nny = highResolution ? ny : 2;
                TriangleSet<T> rectSet = constructRectangle<T>(llx, lly, nnx, nny);
                rectSet.translate(pos);
                triangleSet->append(rectSet);
            }
            std::string fname =
                createFileName(
                    outDir + stlBaseName + "_in_finest_lattice_units_process_", iProcess, 8)
                + ".stl";
            triangleSet->writeBinarySTL(fname);
            delete triangleSet;
            triangleSet = 0;
        }

        highResolution = false;
        for (int level = minLeafLevel; level <= maxLeafLevel; level++) {
            bool gatherOverlaps = false;  // We are interested in leaf nodes at the moment.
            int whichLevel = level;
            plint whichProcess = -1;  // All processes.
            GatherQuadtreeRectsInLatticeUnits<T> gatherQuadtreeRectsInLatticeUnits(
                gatherOverlaps, maxLeafLevel, whichLevel, whichProcess);
            processQuadtreePostOrder(root, gatherQuadtreeRectsInLatticeUnits);

            triangleSet = new TriangleSet<T>(DBL);
            for (plint iRect = 0;
                 iRect < (plint)gatherQuadtreeRectsInLatticeUnits.getRects().size(); iRect++) {
                Rect<T> rect = gatherQuadtreeRectsInLatticeUnits.getRects()[iRect];
                Array<T, 2> lowerLeftCorner = rect.lowerLeftCorner;
                Array<T, 2> upperRightCorner = rect.upperRightCorner;
                Array<T, 3> pos;
                pos[0] = lowerLeftCorner[0];
                pos[1] = lowerLeftCorner[1];
                pos[2] = 0;
                T llx = upperRightCorner[0] - lowerLeftCorner[0];
                T lly = upperRightCorner[1] - lowerLeftCorner[1];
                plint nnx = highResolution ? nx : 2;
                plint nny = highResolution ? ny : 2;
                TriangleSet<T> rectSet = constructRectangle<T>(llx, lly, nnx, nny);
                rectSet.translate(pos);
                triangleSet->append(rectSet);
            }
            std::string fname =
                createFileName(outDir + stlBaseName + "_in_finest_lattice_units_level_", level, 2)
                + ".stl";
            triangleSet->writeBinarySTL(fname);
            delete triangleSet;
            triangleSet = 0;
        }

        highResolution = false;
        for (int level = minLeafLevel; level < maxLeafLevel; level++) {
            bool gatherOverlaps = true;  // We are interested in overlaps at the moment.
            int whichLevel = level;
            plint whichProcess = -1;  // All processes.
            GatherQuadtreeRectsInLatticeUnits<T> gatherQuadtreeRectsInLatticeUnits(
                gatherOverlaps, maxLeafLevel, whichLevel, whichProcess);
            processQuadtreePostOrder(root, gatherQuadtreeRectsInLatticeUnits);

            triangleSet = new TriangleSet<T>(DBL);
            for (plint iRect = 0;
                 iRect < (plint)gatherQuadtreeRectsInLatticeUnits.getRects().size(); iRect++) {
                Rect<T> rect = gatherQuadtreeRectsInLatticeUnits.getRects()[iRect];
                Array<T, 2> lowerLeftCorner = rect.lowerLeftCorner;
                Array<T, 2> upperRightCorner = rect.upperRightCorner;
                Array<T, 3> pos;
                pos[0] = lowerLeftCorner[0];
                pos[1] = lowerLeftCorner[1];
                pos[2] = 0;
                T llx = upperRightCorner[0] - lowerLeftCorner[0];
                T lly = upperRightCorner[1] - lowerLeftCorner[1];
                plint nnx = highResolution ? nx : 2;
                plint nny = highResolution ? ny : 2;
                TriangleSet<T> rectSet = constructRectangle<T>(llx, lly, nnx, nny);
                rectSet.translate(pos);
                triangleSet->append(rectSet);
            }
            std::string fname =
                createFileName(
                    outDir + stlBaseName + "_overlaps_in_finest_lattice_units_level_", level, 2)
                + ".stl";
            triangleSet->writeBinarySTL(fname);
            delete triangleSet;
            triangleSet = 0;
        }

        if (verbose) {
            (*outS) << "done." << std::endl;
            (*outS) << std::endl;
        }
    }

    // Write grid statistics.

    ComputeQuadtreeGridStatistics<T> computeQuadtreeGridStatistics(
        minLeafLevel, maxLeafLevel, numProcesses, numCellsPerBlock);
    processQuadtreePostOrder(root, computeQuadtreeGridStatistics);

    if (verbose) {
        (*outS) << "----------------------" << std::endl;
        (*outS) << "Quadtree Grid Statistics" << std::endl;
        (*outS) << "----------------------" << std::endl;
        (*outS) << std::endl;

        plint numLeafBlocks = 0;
        plint numOverlapBlocks = 0;
        plint numBlocks = 0;
        for (int level = minLeafLevel; level <= maxLeafLevel; level++) {
            plint numLeafBlocksOnLevel =
                computeQuadtreeGridStatistics.getNumLeafBlocksOnLevel(level);
            plint numOverlapBlocksOnLevel =
                computeQuadtreeGridStatistics.getNumOverlapBlocksOnLevel(level);
            plint numBlocksOnLevel = numLeafBlocksOnLevel + numOverlapBlocksOnLevel;

            numLeafBlocks += numLeafBlocksOnLevel;
            numOverlapBlocks += numOverlapBlocksOnLevel;
            numBlocks += numBlocksOnLevel;

            (*outS) << "On level: " << level << std::endl;
            (*outS) << "    Number of blocks (not overlaps)          : " << numLeafBlocksOnLevel
                    << std::endl;
            (*outS) << "    Number of overlap blocks                 : " << numOverlapBlocksOnLevel
                    << std::endl;
            (*outS) << "    Total number of blocks                   : " << numBlocksOnLevel
                    << std::endl;
            (*outS) << "    Number of lattice nodes (not in overlaps): "
                    << numLeafBlocksOnLevel * numCellsPerBlock << std::endl;
            (*outS) << "    Number of overlap lattice nodes          : "
                    << numOverlapBlocksOnLevel * numCellsPerBlock << std::endl;
            (*outS) << "    Total number of lattice nodes            : "
                    << numBlocksOnLevel * numCellsPerBlock << std::endl;
            (*outS) << std::endl;
            for (plint iProcess = 0; iProcess < numProcesses; iProcess++) {
                plint numBlocksOnLevelOnProcess =
                    computeQuadtreeGridStatistics.getNumBlocksOnLevelOnProcess(level, iProcess);
                (*outS) << "    On process: " << std::right << std::setw(3) << iProcess
                        << "; Total number of blocks: " << std::setw(3) << numBlocksOnLevelOnProcess
                        << "; Relative load: "
                        << computeQuadtreeGridStatistics.getRelativeLoadOnLevelOnProcess(
                               level, iProcess)
                        << std::endl;
            }
            (*outS) << std::endl;
            (*outS) << "    Mean of relative load per process on this level              : " << 1
                    << std::endl;
            (*outS) << "    Standard deviation of relative load per process on this level: "
                    << computeQuadtreeGridStatistics.getStandardDeviationOfRelativeLoadOnLevel(
                           level)
                    << std::endl;
            (*outS) << "    Range of relative load per process (max - min) on this level : "
                    << computeQuadtreeGridStatistics.getRangeOfRelativeLoadOnLevel(level)
                    << std::endl;
            (*outS) << std::endl;
        }

        for (plint iProcess = 0; iProcess < numProcesses; iProcess++) {
            plint numBlocksOnProcess =
                computeQuadtreeGridStatistics.getNumBlocksOnProcess(iProcess);
            (*outS) << "On process: " << iProcess << std::endl;
            (*outS) << "    Total number of blocks               : " << numBlocksOnProcess
                    << std::endl;
            (*outS) << "    Total number of cells                : "
                    << numBlocksOnProcess * numCellsPerBlock << std::endl;
            (*outS) << "    Relative load (all levels considered): "
                    << computeQuadtreeGridStatistics.getRelativeLoadOnProcess(iProcess)
                    << std::endl;
        }
        (*outS) << std::endl;

        (*outS) << "All levels considered: " << std::endl;
        (*outS) << "    Number of blocks (not overlaps)          : " << numLeafBlocks << std::endl;
        (*outS) << "    Number of overlap blocks                 : " << numOverlapBlocks
                << std::endl;
        (*outS) << "    Total number of blocks                   : " << numBlocks << std::endl;
        (*outS) << "    Number of lattice nodes (not in overlaps): "
                << numLeafBlocks * numCellsPerBlock << std::endl;
        (*outS) << "    Number of overlap lattice nodes          : "
                << numOverlapBlocks * numCellsPerBlock << std::endl;
        (*outS) << "    Total number of lattice nodes            : " << numBlocks * numCellsPerBlock
                << std::endl;
        (*outS) << std::endl;

        (*outS) << "All processes considered: " << std::endl;
        (*outS) << "    Mean of relative load per process                                      : "
                << 1 << std::endl;
        (*outS) << "    Standard deviation of relative load per process (all levels considered): "
                << computeQuadtreeGridStatistics.getStandardDeviationOfRelativeLoad() << std::endl;
        (*outS) << "    Range of relative load per process (max - min)  (all levels considered): "
                << computeQuadtreeGridStatistics.getRangeOfRelativeLoad() << std::endl;

        (*outS) << std::endl;

        (*outS) << "At finest level  : dx = " << dxFinest << std::endl;
        (*outS) << "At coarsest level: dx = "
                << dxFinest * util::intTwoToThePower(maxLeafLevel - minLeafLevel) << std::endl;
        (*outS) << std::endl;

        (*outS) << "Uniform block size: " << nx << " x " << ny << std::endl;
        (*outS) << std::endl;
    }

    bool allProcessesHaveBlocks = true;
    for (plint iProcess = 0; iProcess < numProcesses; iProcess++) {
        plint numBlocksOnProcess = computeQuadtreeGridStatistics.getNumBlocksOnProcess(iProcess);
        if (numBlocksOnProcess == 0) {
            allProcessesHaveBlocks = false;
            break;
        }
    }
    if (!allProcessesHaveBlocks) {
        (*errS) << std::endl;
        (*errS) << "The Quadtree grid cannot be used by Palabos: there are processes that have no "
                   "blocks."
                << std::endl;
        exit(1);
    }

    // Construct the QuadtreeGridStructure.

    if (verbose) {
        (*outS) << "Constructing the quadtree grid structure... " << std::flush;
    }
    QuadtreeGridStructure quadtreeGridStructure;
    ConstructQuadtreeGridStructure<T> constructQuadtreeGridStructure(
        quadtreeGridStructure, minLeafLevel);
    quadtreePeriodicExtension =
        new QuadtreePeriodicExtension<QuadtreeData<T> >(root, xPeriodic, yPeriodic);
    root = quadtreePeriodicExtension->get();
    processQuadtreePostOrder(root, constructQuadtreeGridStructure);
    root = quadtreePeriodicExtension->release();
    delete quadtreePeriodicExtension;
    quadtreePeriodicExtension = 0;
    if (verbose) {
        (*outS) << "done." << std::endl;
        (*outS) << std::endl;

        (*outS) << "Level bounding boxes (in lattice units of the respective level):" << std::endl;
        for (int level = minLeafLevel; level <= maxLeafLevel; level++) {
            (*outS) << "    Quadtree level " << level << ": ";
            Box2D bb = quadtreeGridStructure.getBoundingBox(level - minLeafLevel);
            (*outS) << " bounding box = [" << bb.x0 << ", " << bb.x1 << "; " << bb.y0 << ", "
                    << bb.y1 << "; "
                    << "] " << std::endl;
        }
        (*outS) << std::endl;
    }

    freeQuadtree(root);

    return (quadtreeGridStructure);
}

template <typename T>
Rect<T> const &QuadtreeGridGenerator<T>::getFullDomain() const
{
    return (fullDomain);
}

template <typename T>
int QuadtreeGridGenerator<T>::getMinLevel() const
{
    return (minLeafLevel);
}

template <typename T>
int QuadtreeGridGenerator<T>::getMaxLevel() const
{
    return (maxLeafLevel);
}

template <typename T>
plint QuadtreeGridGenerator<T>::getNumProcesses() const
{
    return (numProcesses);
}

template <typename T>
plint QuadtreeGridGenerator<T>::getBlockNx() const
{
    return (nx);
}

template <typename T>
plint QuadtreeGridGenerator<T>::getBlockNy() const
{
    return (ny);
}

template <typename T>
T QuadtreeGridGenerator<T>::getDxFinestLevel() const
{
    return (dxFinest);
}

template <typename T>
std::string QuadtreeGridGenerator<T>::getOutDir() const
{
    return (outDir);
}

template <typename T>
void QuadtreeGridGenerator<T>::setOutputAndErrorStreams(
    Parallel_ostream &outStream, Parallel_ostream &errStream)
{
    outS = &outStream;
    errS = &errStream;
}

}  // namespace plb

#endif  // QUADTREE_GRID_GENERATOR_HH
