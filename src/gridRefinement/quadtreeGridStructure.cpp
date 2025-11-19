

#include "gridRefinement/quadtreeGridStructure.h"

#include "core/util.h"
#include "gridRefinement/quadtree.h"
#include "io/parallelIO.h"
#include "libraryInterfaces/TINYXML_xmlIO.h"
#include "libraryInterfaces/TINYXML_xmlIO.hh"
#include "multiBlock/sparseBlockStructure2D.h"
#include "multiBlock/threadAttribution.h"
// #include "interfaceGeneration/boxLogic3D.h"
// #include "interfaceGeneration/boxLogic3D.hh"

#include <algorithm>  // std::random_shuffle
#include <map>
#include <vector>

namespace plb {

QuadtreeGridStructure::QuadtreeGridStructure() : maxLevel(-1), maxProcessId(-1) { }

QuadtreeGridStructure::QuadtreeGridStructure(std::string xmlFileName) :
    maxLevel(-1), maxProcessId(-1)
{
    abortIfCannotOpenFileForReading(xmlFileName);
    XMLreader document(xmlFileName);

    XMLreaderProxy blocks = document["block"];
    for (; blocks.isValid(); blocks = blocks.iterId()) {
        plint blockId = blocks.getId();
        Array<plint, 4> domain;
        plint level;
        plint processId;
        blocks["bulk"].read<plint, 4>(domain);
        blocks["level"].read(level);
        blocks["processId"].read(processId);
        Box2D bulk(domain[0], domain[1], domain[2], domain[3]);
        bool isOverlap = false;  // By definition.
        addBlock(blockId, bulk, level, processId, isOverlap);
    }

    XMLreaderProxy overlaps = document["metadata"]["overlap"];
    for (; overlaps.isValid(); overlaps = overlaps.iterId()) {
        plint blockId = overlaps.getId();
        Array<plint, 4> domain;
        plint level;
        plint processId;
        overlaps["bulk"].read<plint, 4>(domain);
        overlaps["level"].read(level);
        overlaps["processId"].read(processId);
        Box2D bulk(domain[0], domain[1], domain[2], domain[3]);
        bool isOverlap = true;  // By definition.
        addBlock(blockId, bulk, level, processId, isOverlap);
    }

    XMLreaderProxy neighborBlockIds = document["metadata"]["neighborBlockIds"];
    for (; neighborBlockIds.isValid(); neighborBlockIds = neighborBlockIds.iterId()) {
        plint blockId = neighborBlockIds.getId();
        Array<plint, 8> ids;
        neighborBlockIds.read<plint, 8>(ids);
        addNeighborBlockIds(blockId, ids);
    }
}

void QuadtreeGridStructure::addBlock(
    plint blockId, Box2D const &bulk, plint level, plint processId, bool isOverlap)
{
    PLB_ASSERT(blockId >= 0 && level >= 0 && processId >= 0);

    maxLevel = std::max(maxLevel, level);
    maxProcessId = std::max(maxProcessId, processId);

    if (boundingBoxes.find(level) == boundingBoxes.end()) {
        boundingBoxes[level] = bulk;
    } else {
        boundingBoxes[level] = bound(boundingBoxes[level], bulk);
    }

    // PLB_ASSERT(blocks.find(blockId) == blocks.end());
    blocks[blockId].bulk = bulk;
    blocks[blockId].level = level;
    blocks[blockId].processId = processId;
    blocks[blockId].isOverlap = isOverlap;
}

void QuadtreeGridStructure::addNeighborBlockIds(plint blockId, Array<plint, 8> const &ids)
{
    PLB_ASSERT(blockId >= 0);
    // PLB_ASSERT(neighborBlockIds.find(blockId) == neighborBlockIds.end());
    neighborBlockIds[blockId] = ids;
}

bool QuadtreeGridStructure::removeBlock(plint blockId, bool removeConnectivityInfo)
{
    std::map<plint, Block>::const_iterator it = blocks.find(blockId);
    if (it == blocks.end()) {
        return (false);
    }

    plint levelOfRemovedBlock = it->second.level;

    plint numRemovedBlocks = blocks.erase(blockId);
    if (removeConnectivityInfo) {
        (void)removeNeighborBlockIds(blockId);
    }

    // If a block was indeed removed, then we need to update all the relevant information.
    if (numRemovedBlocks != 0) {
        maxLevel = -1;
        maxProcessId = -1;
        for (std::map<plint, Block>::const_iterator it = blocks.begin(); it != blocks.end(); ++it) {
            Block const &block = it->second;
            maxLevel = std::max(maxLevel, block.level);
            maxProcessId = std::max(maxProcessId, block.processId);
        }

#ifdef PLB_DEBUG
        plint numRemovedLevels = boundingBoxes.erase(levelOfRemovedBlock);
#endif
        PLB_ASSERT(numRemovedLevels == 1);
        for (std::map<plint, Block>::const_iterator it = blocks.begin(); it != blocks.end(); ++it) {
            Block const &block = it->second;
            if (block.level == levelOfRemovedBlock) {
                if (boundingBoxes.find(block.level) == boundingBoxes.end()) {
                    boundingBoxes[block.level] = block.bulk;
                } else {
                    boundingBoxes[block.level] = bound(boundingBoxes[block.level], block.bulk);
                }
            }
        }
    }

    return (numRemovedBlocks == 1);
}

bool QuadtreeGridStructure::removeNeighborBlockIds(plint blockId)
{
    plint numRemoved = neighborBlockIds.erase(blockId);
    return (numRemoved == 1);
}

plint QuadtreeGridStructure::getNumLevels() const
{
    return (maxLevel + 1);
}

plint QuadtreeGridStructure::getNumProcesses() const
{
    return (maxProcessId + 1);
}

Box2D QuadtreeGridStructure::getBoundingBox(plint level) const
{
    std::map<plint, Box2D>::const_iterator it = boundingBoxes.find(level);
    PLB_ASSERT(it != boundingBoxes.end());
    return (it->second);
}

Box2D QuadtreeGridStructure::getClosedCover(plint level) const
{
    PLB_ASSERT(level >= 0 && level <= maxLevel);

    plint levelCount = 0;
    Box2D openCoverAtMaxLevel;
    std::map<plint, Box2D>::const_iterator boundingBoxIt = boundingBoxes.begin();
    for (; boundingBoxIt != boundingBoxes.end(); ++boundingBoxIt) {
        plint boundingBoxLevel = boundingBoxIt->first;
        Box2D closedBoundingBoxAtLevel(boundingBoxIt->second);
        Box2D openBoundingBoxAtLevel(closedBoundingBoxAtLevel);
        openBoundingBoxAtLevel.x1++;
        openBoundingBoxAtLevel.y1++;
        Box2D openBoundingBoxAtMaxLevel(
            openBoundingBoxAtLevel.multiply(util::intTwoToThePower(maxLevel - boundingBoxLevel)));
        if (levelCount == 0) {
            openCoverAtMaxLevel = openBoundingBoxAtMaxLevel;
        } else {
            openCoverAtMaxLevel = bound(openCoverAtMaxLevel, openBoundingBoxAtMaxLevel);
        }
        levelCount++;
    }
    PLB_ASSERT(levelCount == (maxLevel + 1));

    Box2D openCoverAtLevel(openCoverAtMaxLevel.divide(util::intTwoToThePower(maxLevel - level)));
    Box2D closedCoverAtLevel(openCoverAtLevel);
    closedCoverAtLevel.x1--;
    closedCoverAtLevel.y1--;

    return (closedCoverAtLevel);
}

bool QuadtreeGridStructure::neighborIsAtSameLevel(plint blockId, plint direction) const
{
    std::map<plint, Block>::const_iterator blockIt = blocks.find(blockId);
    std::map<plint, Array<plint, 8> >::const_iterator neighborBlockIdsIt =
        neighborBlockIds.find(blockId);

    PLB_ASSERT(blockIt != blocks.end());
    PLB_ASSERT(neighborBlockIdsIt != neighborBlockIds.end());
    PLB_ASSERT(direction >= 0 && direction < 26);

    plint neighborId = neighborBlockIdsIt->second[direction];
    if (neighborId >= 0) {
        std::map<plint, Block>::const_iterator neighborIt = blocks.find(neighborId);
        PLB_ASSERT(neighborIt != blocks.end());
        return (blockIt->second.level == neighborIt->second.level);
    }
    return (false);
}

bool QuadtreeGridStructure::neighborIsAtCoarserLevel(plint blockId, plint direction) const
{
    std::map<plint, Block>::const_iterator blockIt = blocks.find(blockId);
    std::map<plint, Array<plint, 8> >::const_iterator neighborBlockIdsIt =
        neighborBlockIds.find(blockId);

    PLB_ASSERT(blockIt != blocks.end());
    PLB_ASSERT(neighborBlockIdsIt != neighborBlockIds.end());
    PLB_ASSERT(direction >= 0 && direction < 8);

    plint neighborId = neighborBlockIdsIt->second[direction];
    if (neighborId >= 0) {
        std::map<plint, Block>::const_iterator neighborIt = blocks.find(neighborId);
        PLB_ASSERT(neighborIt != blocks.end());
        return (blockIt->second.level > neighborIt->second.level);
    }
    return (false);
}

bool QuadtreeGridStructure::neighborIsAtFinerLevel(plint blockId, plint direction) const
{
    typedef QuadtreeTables OT;

#ifdef PLB_DEBUG
    std::map<plint, Block>::const_iterator blockIt = blocks.find(blockId);
#endif
    std::map<plint, Array<plint, 8> >::const_iterator neighborBlockIdsIt =
        neighborBlockIds.find(blockId);

    PLB_ASSERT(blockIt != blocks.end());
    PLB_ASSERT(neighborBlockIdsIt != neighborBlockIds.end());
    PLB_ASSERT(direction >= 0 && direction < 8);

    plint neighborId = neighborBlockIdsIt->second[direction];
    return (neighborId == OT::smaller());
}

bool QuadtreeGridStructure::neighborIsBoundary(plint blockId, plint direction) const
{
    typedef QuadtreeTables OT;

#ifdef PLB_DEBUG
    std::map<plint, Block>::const_iterator blockIt = blocks.find(blockId);
#endif
    std::map<plint, Array<plint, 8> >::const_iterator neighborBlockIdsIt =
        neighborBlockIds.find(blockId);

    PLB_ASSERT(blockIt != blocks.end());
    PLB_ASSERT(neighborBlockIdsIt != neighborBlockIds.end());
    PLB_ASSERT(direction >= 0 && direction < 8);

    plint neighborId = neighborBlockIdsIt->second[direction];
    return (neighborId == OT::border());
}

bool QuadtreeGridStructure::neighborIsAllocated(plint blockId, plint direction) const
{
    typedef QuadtreeTables OT;

#ifdef PLB_DEBUG
    std::map<plint, Block>::const_iterator blockIt = blocks.find(blockId);
#endif
    std::map<plint, Array<plint, 8> >::const_iterator neighborBlockIdsIt =
        neighborBlockIds.find(blockId);

    PLB_ASSERT(blockIt != blocks.end());
    PLB_ASSERT(neighborBlockIdsIt != neighborBlockIds.end());
    PLB_ASSERT(direction >= 0 && direction < 8);

    plint neighborId = neighborBlockIdsIt->second[direction];
    return (!(neighborId == OT::undef()));
}

void QuadtreeGridStructure::getBlock(
    plint blockId, Box2D &bulk, plint &level, plint &processId) const
{
    std::map<plint, Block>::const_iterator it = blocks.find(blockId);
    PLB_ASSERT(it != blocks.end());
    Block const &block = it->second;
    bulk = block.bulk;
    level = block.level;
    processId = block.processId;
}

Array<plint, 8> QuadtreeGridStructure::getNeighborBlockIds(plint blockId) const
{
    std::map<plint, Array<plint, 8> >::const_iterator it = neighborBlockIds.find(blockId);
    PLB_ASSERT(it != neighborBlockIds.end());
    return (it->second);
}

bool QuadtreeGridStructure::isOverlap(plint blockId) const
{
    std::map<plint, Block>::const_iterator it = blocks.find(blockId);
    PLB_ASSERT(it != blocks.end());
    return (it->second.isOverlap);
}

std::vector<plint> QuadtreeGridStructure::getBlockIdsAtLevel(
    plint level, bool includeOverlaps) const
{
    PLB_ASSERT(level >= 0 && level <= maxLevel);

    std::vector<plint> blockIds;
    for (std::map<plint, Block>::const_iterator it = blocks.begin(); it != blocks.end(); ++it) {
        plint blockId = it->first;
        Block const &block = it->second;
        if (block.level == level && (includeOverlaps || !block.isOverlap)) {
            blockIds.push_back(blockId);
        }
    }

    return (blockIds);
}

std::vector<plint> QuadtreeGridStructure::getOverlapBlockIdsAtLevel(plint level) const
{
    PLB_ASSERT(level >= 0 && level <= maxLevel);

    std::vector<plint> blockIds;
    for (std::map<plint, Block>::const_iterator it = blocks.begin(); it != blocks.end(); ++it) {
        plint blockId = it->first;
        Block const &block = it->second;
        if (block.level == level && block.isOverlap) {
            blockIds.push_back(blockId);
        }
    }

    return (blockIds);
}

MultiBlockManagement2D QuadtreeGridStructure::getMultiBlockManagement(
    plint level, Box2D const &boundingBox, plint envelopeWidth) const
{
    typedef QuadtreeTables QT;
    PLB_ASSERT(level >= 0 && level <= maxLevel);
    PLB_ASSERT(envelopeWidth >= 0);

    SparseBlockStructure2D sparseBlock(boundingBox);
    ExplicitThreadAttribution threadAttribution;

    std::map<plint, Box2D>::const_iterator boundingBoxIt = boundingBoxes.find(level);
    PLB_ASSERT(boundingBoxIt != boundingBoxes.end());
    Box2D const &boundingBoxAtLevel = boundingBoxIt->second;

    if (doesIntersect(boundingBoxAtLevel, boundingBox)) {  // This is meant as an optimization.

        // for each process id ...
        for (plint iP = 0; iP < getNumProcesses(); ++iP) {
            // ... get all blocks at level "level"
            std::vector<std::pair<plint, Box2D> > minBlks =
                getBlocksAndIdsAtLevelAndProcessorId(level, iP);
            plint minNumBlks = (plint)minBlks.size();
            // pcout << "========Min Num Blocks = " << minNumBlks << std::endl;

            for (std::vector<std::pair<plint, Box2D> >::iterator it = minBlks.begin();
                 it != minBlks.end(); ++it)
            {
                plint blockId = it->first;
                Box2D &bulk = it->second;
                if (!blocks.at(blockId).isOverlap) {
                    if (neighborIsAtCoarserLevel(blockId, QT::edge0P())) {
                        bulk.x1--;
                    }
                    if (neighborIsAtCoarserLevel(blockId, QT::edge1P())) {
                        bulk.y1--;
                    }
                }
            }

            minBlks = mergeBlocks(minBlks);
            minNumBlks = (plint)minBlks.size();
            // pcout << "======= Old Num Blocks = " << minNumBlks << std::endl;

            do {
                minNumBlks = (plint)minBlks.size();
                minBlks = mergeBlocks(minBlks);
            } while (minNumBlks != (plint)minBlks.size());
            // minNumBlks = (plint)minBlks.size();
            // pcout << "======= Min Num Blocks = " << minNumBlks << std::endl;

            if (minNumBlks > 0) {
                for (std::vector<std::pair<plint, Box2D> >::iterator it = minBlks.begin();
                     it != minBlks.end(); ++it)
                {
                    // Although not all merged bulks may have intersections with the boundingBox,
                    // we retain their blockId (which does not correspond anymore to the blockId
                    // of the original grid structure file since blocks have been merged).
                    Box2D intersection;
                    if (intersect(it->second, boundingBox, intersection)) {
                        sparseBlock.addBlock(intersection, it->first);
                        threadAttribution.addBlock(it->first, iP);
                    }
                }
            }
        }
    }

    return (MultiBlockManagement2D(sparseBlock, threadAttribution.clone(), envelopeWidth, level));
}

MultiBlockManagement2D QuadtreeGridStructure::getMultiBlockManagement(
    plint level, plint envelopeWidth) const
{
    PLB_ASSERT(level >= 0 && level <= maxLevel);
    std::map<plint, Box2D>::const_iterator boundingBoxIt = boundingBoxes.find(level);
    PLB_ASSERT(boundingBoxIt != boundingBoxes.end());
    Box2D const &boundingBox = boundingBoxIt->second;
    return (getMultiBlockManagement(level, boundingBox, envelopeWidth));
}

std::vector<Box2D> QuadtreeGridStructure::computeBoxDifference(
    Box2D const &box, std::vector<Box2D> const &boxesToBeRemoved) const
{
    std::vector<Box2D> boxes;
    boxes.push_back(box);
    for (plint iBoxToBeRemoved = 0; iBoxToBeRemoved < (plint)boxesToBeRemoved.size();
         iBoxToBeRemoved++) {
        std::vector<Box2D> boxDifference;
        for (plint iBox = 0; iBox < (plint)boxes.size(); iBox++) {
            except(boxes[iBox], boxesToBeRemoved[iBoxToBeRemoved], boxDifference);
        }
        std::swap(boxes, boxDifference);
    }

    return (boxes);
}

// returns all the blocks that are located at a certain level located on a certain processor
std::vector<std::pair<plint, Box2D> > QuadtreeGridStructure::getBlocksAndIdsAtLevelAndProcessorId(
    plint level, plint processId) const
{
    std::vector<std::pair<plint, Box2D> > blkAndIdAtLvlAndProcId;
    for (std::map<plint, Block>::const_iterator it = blocks.begin(); it != blocks.end(); ++it) {
        plint blockId = it->first;
        Block const &block = it->second;
        if (block.level == level && block.processId == processId) {
            // but overlap blocks at the beginning. useful to merge them first
            if (!block.isOverlap) {
                blkAndIdAtLvlAndProcId.push_back(std::pair<plint, Box2D>(blockId, block.bulk));
            } else {
                blkAndIdAtLvlAndProcId.insert(
                    blkAndIdAtLvlAndProcId.begin(), std::pair<plint, Box2D>(blockId, block.bulk));
            }
        }
    }
    return blkAndIdAtLvlAndProcId;
}

// try to merge as many possible blocks in a vector of blocks.
// The blocks must be at the same level and at the same processorId.
// Comsumes the blkMerge.
std::vector<std::pair<plint, Box2D> > QuadtreeGridStructure::mergeBlocks(
    std::vector<std::pair<plint, Box2D> > const &blkToMerge) const
{
    std::vector<std::pair<plint, Box2D> > result = blkToMerge;
    std::sort(result.begin(), result.end());

    plint size = 0;
    while (size != (plint)result.size()) {
        size = (plint)result.size();
        for (plint iA = 0; iA < (plint)result.size(); ++iA) {
            for (plint iB = iA + 1; iB < (plint)result.size(); ++iB) {
                bool merged = merge(result[iA].second, result[iB].second);
                if (merged) {
                    result.erase(result.begin() + iB);
                    iB -= 1;
                }
            }
        }
    }

    return result;
}

MultiBlockManagement2D QuadtreeGridStructure::getMultiBlockManagementForOutput(
    plint level, Box2D const &boundingBox, bool crop, plint envelopeWidth) const
{
    typedef QuadtreeTables OT;

    PLB_ASSERT(level >= 0 && level <= maxLevel);
    PLB_ASSERT(envelopeWidth >= 0);

    SparseBlockStructure2D sparseBlock(boundingBox);
    ExplicitThreadAttribution threadAttribution;

    std::map<plint, Box2D>::const_iterator boundingBoxIt = boundingBoxes.find(level);
    PLB_ASSERT(boundingBoxIt != boundingBoxes.end());
    Box2D const &boundingBoxAtLevel = boundingBoxIt->second;

    if (doesIntersect(boundingBoxAtLevel, boundingBox)) {  // This is meant as an optimization.
        plint id = 0;
        for (std::map<plint, Block>::const_iterator it = blocks.begin(); it != blocks.end(); ++it) {
            plint blockId = it->first;
            Block const &block = it->second;
            if (block.level == level && !block.isOverlap) {
                plint xMargin = 0;
                plint yMargin = 0;
                plint h = 1;

                if (neighborIsAtCoarserLevel(blockId, OT::edge0P())
                    || (level != 0 && neighborIsBoundary(blockId, OT::edge0P()) && crop))
                {
                    xMargin = h;
                }
                if (neighborIsAtCoarserLevel(blockId, OT::edge1P())
                    || (level != 0 && neighborIsBoundary(blockId, OT::edge1P()) && crop))
                {
                    yMargin = h;
                }

                Box2D bulk(block.bulk);
                std::vector<Box2D> domainsToBeRemoved;

                if ((neighborIsAtCoarserLevel(blockId, OT::cornerPP())
                     || (level != 0 && neighborIsBoundary(blockId, OT::cornerPP())))
                    && crop)
                {
                    domainsToBeRemoved.push_back(Box2D(bulk.x1, bulk.x1, bulk.y1, bulk.y1));
                }

                bulk.x1 -= xMargin;
                bulk.y1 -= yMargin;

                std::vector<Box2D> domains = computeBoxDifference(bulk, domainsToBeRemoved);

                for (plint iDomain = 0; iDomain < (plint)domains.size(); iDomain++) {
                    Box2D intersection;
                    if (intersect(domains[iDomain], boundingBox, intersection)) {
                        sparseBlock.addBlock(intersection, id);
                        threadAttribution.addBlock(id, block.processId);
                        id++;
                    }
                }
            }
        }
    }

    return (MultiBlockManagement2D(sparseBlock, threadAttribution.clone(), envelopeWidth, level));
}

MultiBlockManagement2D QuadtreeGridStructure::getMultiBlockManagementForOutput(
    plint level, bool crop, plint envelopeWidth) const
{
    PLB_ASSERT(level >= 0 && level <= maxLevel);
    std::map<plint, Box2D>::const_iterator boundingBoxIt = boundingBoxes.find(level);
    PLB_ASSERT(boundingBoxIt != boundingBoxes.end());
    Box2D const &boundingBox = boundingBoxIt->second;
    return (getMultiBlockManagementForOutput(level, boundingBox, crop, envelopeWidth));
}

void QuadtreeGridStructure::writeXML(std::string xmlFileName) const
{
    XMLwriter document;

    for (std::map<plint, Block>::const_iterator it = blocks.begin(); it != blocks.end(); ++it) {
        plint blockId = it->first;
        Block const &block = it->second;
        if (block.isOverlap) {
            continue;
        }
        Box2D bulk(block.bulk);
        plint level(block.level);
        plint processId(block.processId);
        Array<plint, 4> domain(bulk.x0, bulk.x1, bulk.y0, bulk.y1);
        document["block"][blockId]["bulk"].set<plint, 4>(domain);
        document["block"][blockId]["level"].set(level);
        document["block"][blockId]["processId"].set(processId);
    }

    for (std::map<plint, Block>::const_iterator it = blocks.begin(); it != blocks.end(); ++it) {
        plint blockId = it->first;
        Block const &block = it->second;
        if (!block.isOverlap) {
            continue;
        }
        Box2D bulk(block.bulk);
        plint level(block.level);
        plint processId(block.processId);
        Array<plint, 4> domain(bulk.x0, bulk.x1, bulk.y0, bulk.y1);
        document["metadata"]["overlap"][blockId]["bulk"].set<plint, 4>(domain);
        document["metadata"]["overlap"][blockId]["level"].set(level);
        document["metadata"]["overlap"][blockId]["processId"].set(processId);
    }

    for (std::map<plint, Array<plint, 8> >::const_iterator it = neighborBlockIds.begin();
         it != neighborBlockIds.end(); ++it)
    {
        plint blockId = it->first;
        Array<plint, 8> const &neighborIds = it->second;
        document["metadata"]["neighborBlockIds"][blockId].set<plint, 8>(neighborIds);
    }

    document.print(xmlFileName);
}

}  // namespace plb
