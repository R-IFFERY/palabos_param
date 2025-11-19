

#include "gridRefinement/quadtree.h"

#include <vector>

#define LD 0
#define LU 1
#define RD 2
#define RU 3

#define L 4
#define R 5
#define D 6
#define U 7

#define UNDEF -1
#define O     UNDEF

#define BRDR -2
#define SMLR -3

namespace plb {

int QuadtreeTables::edge0N()
{
    return (L);
}
int QuadtreeTables::edge0P()
{
    return (R);
}
int QuadtreeTables::edge1N()
{
    return (D);
}
int QuadtreeTables::edge1P()
{
    return (U);
}

int QuadtreeTables::cornerNN()
{
    return (LD);
}
int QuadtreeTables::cornerNP()
{
    return (LU);
}
int QuadtreeTables::cornerPN()
{
    return (RD);
}
int QuadtreeTables::cornerPP()
{
    return (RU);
}

int QuadtreeTables::border()
{
    return (BRDR);
}
int QuadtreeTables::smaller()
{
    return (SMLR);
}

[[maybe_unused]] int QuadtreeTables::adj(int dir, int quad)
{
    return (adjTab[dir][quad]);
}
[[maybe_unused]] int QuadtreeTables::reflect(int dir, int quad)
{
    return (reflTab[dir][quad]);
}

[[maybe_unused]] int QuadtreeTables::commonEdge(int dir, int quad)
{
    return (comEdgeTab[dir][quad]);
}
int QuadtreeTables::undef()
{
    return (UNDEF);
}

const int QuadtreeTables::adjTab[8][4] = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1},

                                          {1, 1, 0, 0}, {0, 0, 1, 1}, {1, 0, 1, 0}, {0, 1, 0, 1}};

const int QuadtreeTables::reflTab[8][4] = {
    {RU, RD, LU, LD}, {RU, RD, LU, LD}, {RU, RD, LU, LD}, {RU, RD, LU, LD},

    {RD, RU, LD, LU}, {RD, RU, LD, LU}, {LU, LD, RU, RD}, {LU, LD, RU, RD}};

const int QuadtreeTables::comEdgeTab[8][4] = {
    {O, L, D, O}, {L, O, O, U}, {D, O, O, R}, {O, U, R, O},

    {O, O, O, O}, {O, O, O, O}, {O, O, O, O}, {O, O, O, O}};

}  // namespace plb
