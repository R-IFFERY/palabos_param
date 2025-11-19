
#ifndef QUADTREE_HH
#define QUADTREE_HH

#include <cstring>
#include <vector>

#include "gridRefinement/quadtree.h"

namespace plb {

template <typename DataT>
QuadtreeNode<DataT>::QuadtreeNode(QuadtreeNode<DataT> *parent_, DataT *data_) :
    data(data_), parent(parent_)
{
    level =
        (parent != 0
             ? parent->level + 1
             : 0);  // The level must be >= 0 for normal quadtrees. Negative levels are reserved.
    isLeaf = true;
    memset(child, 0, sizeof child);
}

template <typename DataT>
int quadtreeChildType(QuadtreeNode<DataT> *node)
{
    int o = -1;
    if (node->parent != 0) {
        if (node->parent->level >= 0) {  // Normal quadtree.
            for (int i = 0; i < 4; i++) {
                if (node->parent->child[i] == node) {
                    o = i;
                    break;
                }
            }
        } else if (node->parent->level == -1)
        {  // The levels -1 and -2 are reserved for the quadtree periodic extensions.
            o = 3;
        } else if (node->parent->level == -2) {
            o = 0;
        }
    }
    return (o);
}

template <typename DataT>
void freeQuadtree(QuadtreeNode<DataT> *root)
{
    // Bottom-Up deallocation: Start deallocating at the leaves.
    for (int i = 0; i < 4; i++) {
        QuadtreeNode<DataT> *child = root->child[i];
        if (child != 0) {
            if (child->isLeaf) {
                delete child->data;
                delete child;
            } else {
                freeQuadtree(child);
            }
        }
    }
    delete root->data;
    delete root;
}

template <typename DataT, class AssignData>
void splitQuadtreeNode(QuadtreeNode<DataT> *node, AssignData &assignData)
{
    if (node->isLeaf) {
        for (int i = 0; i < 4; i++) {
            QuadtreeNode<DataT> *child = new QuadtreeNode<DataT>(
                node, 0);  // Do not know how to split the data at this point.
            node->child[i] = child;
            assignData(
                node->child[i]);  // Here the user-defined data is assigned to the child node.
        }
        node->isLeaf = false;
    }
}

template <typename DataT>
void getMinMaxQuadtreeLeafNodeLevels(QuadtreeNode<DataT> *root, int &minLevel, int &maxLevel)
{
    // minLevel and maxLevel must be properly initialized before calling this function.
    if (root == 0) {
        return;
    }

    if (root->isLeaf) {
        minLevel = std::min(minLevel, root->level);
        maxLevel = std::max(maxLevel, root->level);
    } else {
        for (int i = 0; i < 4; i++) {
            QuadtreeNode<DataT> *child = root->child[i];
            if (child != 0) {
                getMinMaxQuadtreeLeafNodeLevels(child, minLevel, maxLevel);
            }
        }
    }
}

template <typename DataT, class Process>
void processQuadtreePreOrder(QuadtreeNode<DataT> *root, Process &process)
{
    // Top-Down processing: Start processing at the root.
    process(root);
    for (int i = 0; i < 4; i++) {
        QuadtreeNode<DataT> *child = root->child[i];
        if (child != 0) {
            processQuadtreePreOrder(child, process);
        }
    }
}

template <typename DataT, class Process>
void processQuadtreePostOrder(QuadtreeNode<DataT> *root, Process &process)
{
    // Bottom-Up processing: Start processing at the leaves.
    for (int i = 0; i < 4; i++) {
        QuadtreeNode<DataT> *child = root->child[i];
        if (child != 0) {
            processQuadtreePostOrder(child, process);
        }
    }
    process(root);
}

template <typename DataT>
QuadtreeNode<DataT> *getQuadtreeEqualEdgeNeighbor(QuadtreeNode<DataT> *node, int edge)
{
    typedef QuadtreeTables OT;

    if (node == 0 || node->parent == 0) {
        return (0);
    }

    QuadtreeNode<DataT> *ancestor = 0;
    if (OT::adj(edge, quadtreeChildType(node))) {
        ancestor = getQuadtreeEqualEdgeNeighbor(node->parent, edge);
    } else {
        ancestor = node->parent;
    }

    return (ancestor != 0 ? ancestor->child[OT::reflect(edge, quadtreeChildType(node))] : 0);
}

template <typename DataT>
QuadtreeNode<DataT> *getQuadtreeEqualVertexNeighbor(QuadtreeNode<DataT> *node, int vertex)
{
    typedef QuadtreeTables OT;

    if (node == 0 || node->parent == 0) {
        return (0);
    }

    QuadtreeNode<DataT> *ancestor = 0;
    if (OT::adj(vertex, quadtreeChildType(node))) {
        ancestor = getQuadtreeEqualVertexNeighbor(node->parent, vertex);
    } else if (OT::commonEdge(vertex, quadtreeChildType(node)) != OT::undef()) {
        ancestor = getQuadtreeEqualEdgeNeighbor(
            node->parent, OT::commonEdge(vertex, quadtreeChildType(node)));
    } else {
        ancestor = node->parent;
    }

    return (ancestor != 0 ? ancestor->child[OT::reflect(vertex, quadtreeChildType(node))] : 0);
}

template <typename DataT>
std::vector<QuadtreeNode<DataT> *> gatherQuadtreeEqualNeighbors(QuadtreeNode<DataT> *node)
{
    typedef QuadtreeTables OT;

    int numNeighbors = 8;
    std::vector<QuadtreeNode<DataT> *> neighbors(numNeighbors, (QuadtreeNode<DataT> *)0);

    if (node == 0 || node->parent == 0) {
        return (neighbors);
    }

    neighbors[OT::edge0N()] = getQuadtreeEqualEdgeNeighbor(node, OT::edge0N());
    neighbors[OT::edge0P()] = getQuadtreeEqualEdgeNeighbor(node, OT::edge0P());
    neighbors[OT::edge1N()] = getQuadtreeEqualEdgeNeighbor(node, OT::edge1N());
    neighbors[OT::edge1P()] = getQuadtreeEqualEdgeNeighbor(node, OT::edge1P());

    neighbors[OT::cornerNN()] = getQuadtreeEqualVertexNeighbor(node, OT::cornerNN());
    neighbors[OT::cornerNP()] = getQuadtreeEqualVertexNeighbor(node, OT::cornerNP());
    neighbors[OT::cornerPN()] = getQuadtreeEqualVertexNeighbor(node, OT::cornerPN());
    neighbors[OT::cornerPP()] = getQuadtreeEqualVertexNeighbor(node, OT::cornerPP());

    return (neighbors);
}

template <typename DataT>
QuadtreeNode<DataT> *getQuadtreeGreaterEqualEdgeNeighbor(QuadtreeNode<DataT> *node, int edge)
{
    typedef QuadtreeTables OT;

    if (node == 0) {
        return (0);
    }

    QuadtreeNode<DataT> *ancestor = 0;
    if (node->parent != 0 && OT::adj(edge, quadtreeChildType(node))) {
        ancestor = getQuadtreeGreaterEqualEdgeNeighbor(node->parent, edge);
    } else {
        ancestor = node->parent;
    }

    return (
        ancestor != 0 && !ancestor->isLeaf
            ? ancestor->child[OT::reflect(edge, quadtreeChildType(node))]
            : ancestor);
}

template <typename DataT>
QuadtreeNode<DataT> *getQuadtreeGreaterEqualVertexNeighbor(QuadtreeNode<DataT> *node, int vertex)
{
    typedef QuadtreeTables OT;

    if (node == 0) {
        return (0);
    }

    QuadtreeNode<DataT> *ancestor = 0;
    if (node->parent == 0) {
        ancestor = 0;
    } else if (OT::adj(vertex, quadtreeChildType(node))) {
        ancestor = getQuadtreeGreaterEqualVertexNeighbor(node->parent, vertex);
    } else if (OT::commonEdge(vertex, quadtreeChildType(node)) != OT::undef()) {
        ancestor = getQuadtreeGreaterEqualEdgeNeighbor(
            node->parent, OT::commonEdge(vertex, quadtreeChildType(node)));
    } else {
        ancestor = node->parent;
    }

    return (
        ancestor != 0 && !ancestor->isLeaf
            ? ancestor->child[OT::reflect(vertex, quadtreeChildType(node))]
            : ancestor);
}

template <typename DataT>
std::vector<QuadtreeNode<DataT> *> gatherQuadtreeGreaterEqualNeighbors(QuadtreeNode<DataT> *node)
{
    typedef QuadtreeTables OT;

    int numNeighbors = 8;
    std::vector<QuadtreeNode<DataT> *> neighbors(numNeighbors, (QuadtreeNode<DataT> *)0);

    if (node == 0 || node->parent == 0) {
        return (neighbors);
    }

    neighbors[OT::edge0N()] = getQuadtreeGreaterEqualEdgeNeighbor(node, OT::edge0N());
    neighbors[OT::edge0P()] = getQuadtreeGreaterEqualEdgeNeighbor(node, OT::edge0P());
    neighbors[OT::edge1N()] = getQuadtreeGreaterEqualEdgeNeighbor(node, OT::edge1N());
    neighbors[OT::edge1P()] = getQuadtreeGreaterEqualEdgeNeighbor(node, OT::edge1P());

    neighbors[OT::cornerNN()] = getQuadtreeGreaterEqualVertexNeighbor(node, OT::cornerNN());
    neighbors[OT::cornerNP()] = getQuadtreeGreaterEqualVertexNeighbor(node, OT::cornerNP());
    neighbors[OT::cornerPN()] = getQuadtreeGreaterEqualVertexNeighbor(node, OT::cornerPN());
    neighbors[OT::cornerPP()] = getQuadtreeGreaterEqualVertexNeighbor(node, OT::cornerPP());

    return (neighbors);
}

template <typename DataT>
QuadtreePeriodicExtension<DataT>::QuadtreePeriodicExtension(
    QuadtreeNode<DataT> *originalRoot_, bool xPeriodic_, bool yPeriodic_) :
    originalRoot(originalRoot_),
    periodicExtensionRoot(0),
    parentOfOriginalRoot(0),
    levelOfOriginalRoot(0)
{
    if (originalRoot && (xPeriodic_ || yPeriodic_)) {
        parentOfOriginalRoot = originalRoot->parent;
        levelOfOriginalRoot = originalRoot->level;
        recalibrateOriginalRootLevels(0);

        // Levels -1 and -2 are reserved for the quadtree periodic extensions only!
        // At level -2, only the child 0 is allocated, and at level -1 only the child 7 is
        // allocated. If any of these conventions is changed, the implementation of the
        // quadtreeChildType() function must also be updated.

        periodicExtensionRoot = new QuadtreeNode<DataT>(0, 0);
        periodicExtensionRoot->level = -2;

        periodicExtensionRoot->child[0] = new QuadtreeNode<DataT>(periodicExtensionRoot, 0);
        periodicExtensionRoot->isLeaf = false;

        originalRoot->parent = periodicExtensionRoot->child[0];
        periodicExtensionRoot->child[0]->child[3] = originalRoot;
        periodicExtensionRoot->child[0]->isLeaf = false;

        if (xPeriodic_) {
            periodicExtensionRoot->child[0]->child[1] = periodicExtensionRoot->child[0]->child[3];
            periodicExtensionRoot->child[2] = periodicExtensionRoot->child[0];
        }
        if (yPeriodic_) {
            periodicExtensionRoot->child[0]->child[2] = periodicExtensionRoot->child[0]->child[3];
            periodicExtensionRoot->child[0]->child[0] = periodicExtensionRoot->child[0]->child[1];
            periodicExtensionRoot->child[1] = periodicExtensionRoot->child[0];
            periodicExtensionRoot->child[3] = periodicExtensionRoot->child[2];
        }
    }
}

template <typename DataT>
QuadtreePeriodicExtension<DataT>::~QuadtreePeriodicExtension()
{
    restoreOriginalRootAndDestroyPeriodicExtension();
}

template <typename DataT>
QuadtreeNode<DataT> *QuadtreePeriodicExtension<DataT>::get() const
{
    return (originalRoot);
}

template <typename DataT>
QuadtreeNode<DataT> *QuadtreePeriodicExtension<DataT>::release()
{
    restoreOriginalRootAndDestroyPeriodicExtension();
    return (originalRoot);
}

template <typename DataT>
void QuadtreePeriodicExtension<DataT>::recalibrateOriginalRootLevels(int newRootLevel) const
{
    if (originalRoot->level == newRootLevel) {
        return;
    }

    originalRoot->parent = 0;

    struct RecalibrateLevels {
        RecalibrateLevels(int rootLevel_) : rootLevel(rootLevel_) { }
        void operator()(QuadtreeNode<DataT> *node)
        {
            if (node->parent) {
                node->level = node->parent->level + 1;
            } else {
                node->level = rootLevel;
            }
        }
        int rootLevel;
    };

    RecalibrateLevels recalibrateLevels(newRootLevel);
    processQuadtreePreOrder(originalRoot, recalibrateLevels);
}

template <typename DataT>
void QuadtreePeriodicExtension<DataT>::restoreOriginalRootAndDestroyPeriodicExtension()
{
    if (periodicExtensionRoot) {
        for (int i = 0; i < 4; i++) {
            periodicExtensionRoot->child[0]->child[i] = 0;
        }
        periodicExtensionRoot->child[0]->isLeaf = true;

        delete periodicExtensionRoot->child[0];
        delete periodicExtensionRoot;
        periodicExtensionRoot = 0;

        // Restore originalRoot to its state before the periodic extension.
        recalibrateOriginalRootLevels(levelOfOriginalRoot);
        originalRoot->parent = parentOfOriginalRoot;
    }
}

}  // namespace plb

#endif  // QUADTREE_HH
