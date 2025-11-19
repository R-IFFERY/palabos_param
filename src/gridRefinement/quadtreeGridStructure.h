

#ifndef QUADTREE_GRID_STRUCTURE_H
#define QUADTREE_GRID_STRUCTURE_H

#include <map>
#include <vector>

#include "core/array.h"
#include "core/geometry2D.h"
#include "core/globalDefs.h"
#include "multiBlock/multiBlockManagement2D.h"

namespace plb {

class QuadtreeGridStructure {
public:
    QuadtreeGridStructure();
    QuadtreeGridStructure(std::string xmlFileName);

    void addBlock(plint blockId, Box2D const &bulk, plint level, plint processId, bool isOverlap);
    void addNeighborBlockIds(plint blockId, Array<plint, 8> const &ids);

    bool removeBlock(plint blockId, bool removeConnectivityInfo);
    bool removeNeighborBlockIds(plint blockId);

    plint getNumLevels() const;
    plint getNumProcesses() const;
    Box2D getBoundingBox(plint level) const;
    // Compute a closed cover (full bounding box of all levels) in the units of "level".
    Box2D getClosedCover(plint level) const;

    bool neighborIsAtSameLevel(plint blockId, plint direction) const;
    bool neighborIsAtCoarserLevel(plint blockId, plint direction) const;
    bool neighborIsAtFinerLevel(plint blockId, plint direction) const;
    bool neighborIsBoundary(plint blockId, plint direction) const;
    bool neighborIsAllocated(plint blockId, plint direction) const;

    void getBlock(plint blockId, Box2D &bulk, plint &level, plint &processId) const;
    Array<plint, 8> getNeighborBlockIds(plint blockId) const;
    bool isOverlap(plint blockId) const;

    std::vector<plint> getBlockIdsAtLevel(plint level, bool includeOverlaps) const;
    std::vector<plint> getOverlapBlockIdsAtLevel(plint level) const;

    MultiBlockManagement2D getMultiBlockManagement(
        plint level, Box2D const &boundingBox, plint envelopeWidth = 1) const;
    MultiBlockManagement2D getMultiBlockManagement(plint level, plint envelopeWidth = 1) const;

    MultiBlockManagement2D getMultiBlockManagementForOutput(
        plint level, Box2D const &boundingBox, bool crop, plint envelopeWidth = 1) const;
    MultiBlockManagement2D getMultiBlockManagementForOutput(
        plint level, bool crop, plint envelopeWidth = 1) const;

    void writeXML(std::string xmlFileName) const;

private:
    // This structure holds a bulk, its level,  its assigned process id and if it is an overlap
    // block or not. At each grid refinement level, the bulks are expressed in the coordinates of
    // the specific level.
    struct Block {
        Box2D bulk;
        plint level;
        plint processId;
        bool isOverlap;
    };

    std::vector<Box2D> computeBoxDifference(
        Box2D const &box, std::vector<Box2D> const &boxesToBeRemoved) const;

    std::vector<std::pair<plint, Box2D> > mergeBlocks(
        std::vector<std::pair<plint, Box2D> > const &blkToMerge) const;

    std::vector<std::pair<plint, Box2D> > getBlocksAndIdsAtLevelAndProcessorId(
        plint level, plint processId) const;

private:
    plint maxLevel;
    plint maxProcessId;
    std::map<plint, Box2D>
        boundingBoxes;  // Bounding box at each level (in the units of the same level).

    std::map<plint, Block> blocks;  // All blocks (normal and overlaps).
    std::map<plint, Array<plint, 8> >
        neighborBlockIds;  // Connectivity info for a block.
                           // Each block has 26 neighbors. If a neighbor is at the same
                           // or at a coarser grid level, then its id is stored. If there
                           // are many neighbors that belong to a finer grid level then the
                           // value OctreeTables::smaller() is stored. If there are no
                           // neighbors (domain boundary), then the value OctreeTables::border()
                           // is stored.
                           // Usually, we store the connectivity info for non-overlapping
                           // blocks, this is why we keep it in a separate map.
};

}  // namespace plb

#endif  // QUADTREE_GRID_STRUCTURE_H
