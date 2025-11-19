
#ifndef QUADTREE_H
#define QUADTREE_H

#include <vector>

namespace plb {

template <typename DataT>
struct QuadtreeNode {
    QuadtreeNode(QuadtreeNode<DataT> *parent_, DataT *data_);

    DataT *data;
    int level;
    bool isLeaf;
    QuadtreeNode<DataT> *parent;
    QuadtreeNode<DataT> *child[4];
};

struct QuadtreeTables {
    static int edge0N();
    static int edge0P();
    static int edge1N();
    static int edge1P();

    static int cornerNN();
    static int cornerNP();
    static int cornerPN();
    static int cornerPP();

    static int border();
    static int smaller();

    [[maybe_unused]] static int adj(int dir, int rect);
    [[maybe_unused]] static int reflect(int dir, int rect);
    static int commonFace(int dir, int rect);
    [[maybe_unused]] static int commonEdge(int dir, int rect);
    static int undef();

    static const int adjTab[8][4];
    static const int reflTab[8][4];
    static const int comFaceTab[8][4];
    static const int comEdgeTab[8][4];
};

template <typename DataT>
int quadtreeChildType(QuadtreeNode<DataT> *node);

template <typename DataT>
void freeQuadtree(QuadtreeNode<DataT> *root);

template <typename DataT, class AssignData>
void splitQuadtreeNode(QuadtreeNode<DataT> *node, AssignData &assignData);

template <typename DataT>
void getMinMaxQuadtreeLeafNodeLevels(QuadtreeNode<DataT> *root, int &minLevel, int &maxLevel);

template <typename DataT, class Process>
void processQuadtreePreOrder(QuadtreeNode<DataT> *root, Process &process);

template <typename DataT, class Process>
void processQuadtreePostOrder(QuadtreeNode<DataT> *root, Process &process);

template <typename DataT>
QuadtreeNode<DataT> *getQuadtreeEqualEdgeNeighbor(QuadtreeNode<DataT> *node, int edge);

template <typename DataT>
QuadtreeNode<DataT> *getQuadtreeEqualVertexNeighbor(QuadtreeNode<DataT> *node, int vertex);

template <typename DataT>
std::vector<QuadtreeNode<DataT> *> gatherQuadtreeEqualNeighbors(QuadtreeNode<DataT> *node);

template <typename DataT>
QuadtreeNode<DataT> *getQuadtreeGreaterEqualEdgeNeighbor(QuadtreeNode<DataT> *node, int edge);

template <typename DataT>
QuadtreeNode<DataT> *getQuadtreeGreaterEqualVertexNeighbor(QuadtreeNode<DataT> *node, int vertex);

template <typename DataT>
std::vector<QuadtreeNode<DataT> *> gatherQuadtreeGreaterEqualNeighbors(QuadtreeNode<DataT> *node);

template <typename DataT>
class QuadtreePeriodicExtension {
public:
    // The OctreePeriodicExtension takes full charge of the originalRoot_ and all its subtrees.
    // This means that the user must not use originalRoot_ or any of its subtrees until it is
    // released from the OctreePeriodicExtension. However, the OctreePeriodicExtension does not
    // take over the memory management of the originalRoot_ tree. The user needs to resume
    // its memory management after it is released from the OctreePeriodicExtension.
    QuadtreePeriodicExtension(QuadtreeNode<DataT> *originalRoot_, bool xPeriodic_, bool yPeriodic_);
    ~QuadtreePeriodicExtension();
    QuadtreeNode<DataT> *get() const;
    QuadtreeNode<DataT> *release();

private:
    void recalibrateOriginalRootLevels(int newRootLevel) const;
    void restoreOriginalRootAndDestroyPeriodicExtension();

private:
    QuadtreeNode<DataT> *originalRoot;
    QuadtreeNode<DataT> *periodicExtensionRoot;
    QuadtreeNode<DataT> *parentOfOriginalRoot;
    int levelOfOriginalRoot;
};

}  // namespace plb

#endif  // QUADTREE_H
