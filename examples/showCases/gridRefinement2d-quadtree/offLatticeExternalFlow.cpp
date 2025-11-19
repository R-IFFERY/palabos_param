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

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <map>
#include <sstream>
#include <utility>
#include <vector>

#include "palabos2D.h"
#include "palabos2D.hh"
#include "motion.h"
#include "motion.hh"

using namespace plb;
using namespace std;
typedef double T;

#define RESCALER   ConvectiveNoForceRescaler
#define DESCRIPTOR descriptors::D2Q9Descriptor
T pi = std::acos((T)-1);
struct SimulationParameters {
    /*
     * Parameters set by the user.
     */

    // Geometry.
    Rect<T> fullDomain;
    //    std::string movingBoundaryFileName;  // Files with the static immersed surface geometries.

    // Grid.
    std::string gridDensityFunctionFile;  // File with the discrete grid density function.
    plint numLevels {};
    plint minLeafLevel {};  // Octree leaf levels.
    plint maxLeafLevel {};
    plint nBlock {};  // Block size.

    // Boundary Conditions.
    T inletVelocity {};  // Inlet velocity x-component in physical units.

    int outflowBcType {};  // Type of the outflow boundary condition.
                           // If 0, then a constant velocity is imposed at the outlet.
                           // If 1, then a constant pressure is imposed at the outlet.
                           // If 2, then a velocity Neumann condition is imposed at the outlet.

    Array<T, 4> spongeWidths;  // Sponge zone widths (0.0 for no sponge zone for the corresponding
                               // lattice boundary).
    // Numerics.
    Precision precision {};  // Precision for geometric operations.
    T L_Ref {};              // Length to define the Reynolds number.
    T u_Ref {};              // Characteristic velocity.
    T u_LB {};               // Lattice velocity (w.r.t the characteristic velocity).
    plint maxIter {};        // Maximum number of iterations at the coarsest level.

    // Fluid.

    T rho {};              // Fluid density in physical units
    T Re {};               // Reynolds number.
    T nu {};               // Fluid kinematic viscosity in physical units.
    T ambientPressure {};  // Absolute stagnation pressure in physical units.

    // Output.

    std::string outDir;       // Output directory.
    plint statIter {};        // Number of iterations for terminal output at the coarsest level.
    plint outIter {};         // Number of iterations for disk output at the coarsest level.
    bool computeAverages {};  // Compute average and RMS values or not?
    plint avgIter {};         // Number of iterations to start averaging at the coarsest level.
    plint minOutputLevel {};  // Minimum grid refinement level for output on disk.
    plint maxOutputLevel {};  // Maximum grid refinement level for output on disk.

    bool outputInDomain {};  // Save data on disk in a volume domain or not?
    Rect<T> outputRect;      // Volume domain for disk output.

    plint cpIter {};  // Number of iterations for checkpointing.
    plint abIter {};  // Number of iterations for checking for user-driven program abortion.
    std::string abortFileName;        // File for signaling program abortion (inside the outDir).
    std::string xmlContinueFileName;  // XML file for restarting (inside the outDir).
    std::string baseFileName;         // Basename of the checkpoint files (inside the outDir).
    bool useParallelIO {};  // For a desktop PC this should be "false", for a cluster "true".

    /*
     * Parameters NOT set by the user.
     */

    std::string surfaceName;

    QuadtreeGridStructure qgs;

    plint finestLevel {};
    [[maybe_unused]] T dxCoarsest {};
    T dtCoarsest {};
    T dxFinest {}, dtFinest {};

    T rho_LB {};
    Array<T, 2> inletVelocity_LB;
    std::vector<T> omega;
    Array<T, 2> physicalLocation;

    plint numWalls {};
    vector<Wall<T>> walls;
    vector<plint> startIds;
    vector<int> flags;
    vector<Array<T, 2>> vertices, vertices0;
    vector<T> lengths;
    T targetMaxEdgeLength;
    //    Array<T, 2> mountPoint;    // Mount point of the surface in the physical simulation
    //    domain.
    //    Array<T, 2> mountPointLB;  // Mount point of the surface in the physical simulation
    //    domain. T ampl {};                 // Angle amplitude of the rectangle surface
    //    oscillation. T freq {};                 // Angle frequency of the rectangle surface
    //    oscillation. T amplLB {}, freqLB {};
    plint timeLB {};
    int ibIter {};  // Iterations for the immersed boundary method.
    bool mutex = false;

    plint smallEnvelopeWidth {};
    plint mediumEnvelopeWidth {};
    plint largeEnvelopeWidth {};
    bool incompressibleModel {};
    plint fileNamePadding {};
    bool saveDynamicContent {};

    std::map<plint, std::vector<Box2D>> outputDomains;  // Output domains per output level.
    std::vector<std::string> outputDomainNames;
    std::string timeDir;  // 存储本次仿真的时间文件夹路径
    T currentMaxTime = 0;
};

T toLB(T physVal, plint direction, T dx, Array<T, 2> const &location)
{
    PLB_ASSERT(direction >= 0 && direction <= 1)
    return ((physVal - location[direction]) / dx);
}

[[maybe_unused]] Array<T, 2> toLB(Array<T, 2> const &physVal, T dx, Array<T, 2> const &location)
{
    return ((physVal - location) / dx);
}

void readUserDefinedSimulationParameters(std::string xmlInputFileName, SimulationParameters &param)
{
    XMLreader document(std::move(xmlInputFileName));

    std::vector<T> fullDomainX, fullDomainY, fullDomainZ;
    document["geometry"]["simulationDomain"]["x"].read(fullDomainX);
    PLB_ASSERT(fullDomainX.size() == 2 && fullDomainX[1] > fullDomainX[0])
    document["geometry"]["simulationDomain"]["y"].read(fullDomainY);
    PLB_ASSERT(fullDomainY.size() == 2 && fullDomainY[1] > fullDomainY[0])
    param.fullDomain.lowerLeftCorner[0] = fullDomainX[0];
    param.fullDomain.lowerLeftCorner[1] = fullDomainY[0];
    param.fullDomain.upperRightCorner[0] = fullDomainX[1];
    param.fullDomain.upperRightCorner[1] = fullDomainY[1];
    param.physicalLocation = Array<T, 2>(param.fullDomain.x0(), param.fullDomain.y0());

    //    document["geometry"]["movingBoundaryFileName"].read(param.movingBoundaryFileName);

    document["grid"]["gridDensityFunctionFile"].read(param.gridDensityFunctionFile);
    abortIfCannotOpenFileForReading(param.gridDensityFunctionFile);
    plint numLevels = 0;
    document["grid"]["numLevels"].read(numLevels);
    PLB_ASSERT(numLevels >= 1)
    param.numLevels = numLevels;
    plint maxQuadtreeLevel = 0;
    document["grid"]["maxQuadtreeLevel"].read(maxQuadtreeLevel);
    if (maxQuadtreeLevel - numLevels + 1 < 0) {
        maxQuadtreeLevel = numLevels - 1;
    }
    param.maxLeafLevel = maxQuadtreeLevel;
    param.minLeafLevel = maxQuadtreeLevel - numLevels + 1;
    document["grid"]["nBlock"].read(param.nBlock);
    PLB_ASSERT(param.nBlock >= 6)

    document["numerics"]["targetMaxEdgeLength"].read(param.targetMaxEdgeLength);

    document["motion"]["numWalls"].read(param.numWalls);
    param.walls.resize(param.numWalls);
    for (plint iWall = 0; iWall < param.numWalls; iWall++) {
        std::vector<unsigned int> modes;
        std::vector<T> ampl, offset, period, phase, mountPoint;
        std::string wallID = "wall" + std::to_string(iWall + 1);
        auto &wall = param.walls[iWall];
        // Read ImmersedWall Information
        document["motion"][wallID]["fname"].read(wall.fname);
        //        wall.readWall();
        wall.readWallAndRefine(param.targetMaxEdgeLength);
        // Set walls' motion mode
        document["motion"][wallID]["mountPoint"].read(mountPoint);
        document["motion"][wallID]["mode"].read(modes);
        document["motion"][wallID]["paramFile"].read(wall.paramFile);
        document["motion"][wallID]["ampl"].read(ampl);
        document["motion"][wallID]["offset"].read(offset);
        document["motion"][wallID]["period"].read(period);
        document["motion"][wallID]["phase"].read(phase);

        // Rotation
        if (modes[0] == extFILE && !wall.paramFile.empty()) {
            wall.modes.emplace_back(extFILE, ROT, wall.paramFile[0]);
        } else {
            wall.modes.emplace_back(
                static_cast<motionMode>(modes[0]), ROT,
                ampl[0], offset[0], period[0], phase[0]);
        }

        // Translation
        for (unsigned int iMode = 1; iMode < modes.size(); iMode++) {
            mountPoint[iMode - 1] -= param.physicalLocation[iMode - 1];
            wall.mountPoint[iMode - 1] = mountPoint[iMode - 1];

            if (modes[iMode] == extFILE && wall.paramFile.size() > iMode) {
                wall.modes.emplace_back(extFILE, TR, wall.paramFile[iMode]);
                wall.modes.back().type = TR;  // 明确运动类型为平移
                wall.modes.back().offset = offset[iMode] + mountPoint[iMode - 1];
                wall.modes.back().unit = PHY;  // 保持单位系统一致
            } else {
                offset[iMode] += mountPoint[iMode - 1];
                wall.modes.emplace_back(
                    static_cast<motionMode>(modes[iMode]), TR,
                    ampl[iMode], offset[iMode], period[iMode], phase[iMode]);
            }
        }

    }
    document["motion"]["ibIter"].read(param.ibIter);

    document["boundaryConditions"]["inletVelocity"].read(param.inletVelocity);

    document["boundaryConditions"]["outflowBcType"].read(param.outflowBcType);
    PLB_ASSERT(param.outflowBcType >= 0 && param.outflowBcType <= 3)

    std::vector<T> zoneWidths;
    document["boundaryConditions"]["spongeZones"]["xWidths"].read(zoneWidths);
    PLB_ASSERT(zoneWidths.size() == 2)
    param.spongeWidths[0] = zoneWidths[0];
    param.spongeWidths[1] = zoneWidths[1];
    zoneWidths.clear();
    document["boundaryConditions"]["spongeZones"]["yWidths"].read(zoneWidths);
    PLB_ASSERT(zoneWidths.size() == 2)
    param.spongeWidths[2] = zoneWidths[0];
    param.spongeWidths[3] = zoneWidths[1];
    zoneWidths.clear();

    std::string precision;
    document["numerics"]["precision"].read(precision);
    PLB_ASSERT(
        precision == "FLT" || precision == "DBL" || precision == "LDBL" || precision == "INF")
    if (precision == "FLT") {
        param.precision = FLT;
    } else if (precision == "DBL") {
        param.precision = DBL;
    } else if (precision == "LDBL") {
        param.precision = LDBL;
    } else {
        param.precision = INF;
    }
    document["numerics"]["characteristicLength"].read(param.L_Ref);
    PLB_ASSERT(util::greaterThan_abs(param.L_Ref, (T)0))
    document["numerics"]["characteristicVelocity"].read(param.u_Ref);
    PLB_ASSERT(util::greaterThan_abs(param.u_Ref, (T)0))
    document["numerics"]["uLB"].read(param.u_LB);
    document["numerics"]["maxIter"].read(param.maxIter);
    PLB_ASSERT(param.maxIter > 0)

    document["fluid"]["rho"].read(param.rho);
    document["fluid"]["Re"].read(param.Re);
    param.nu = param.u_Ref * param.L_Ref / param.Re;
    document["fluid"]["ambientPressure"].read(param.ambientPressure);

    std::string outDir;
    document["output"]["outDir"].read(outDir);
    if (outDir[outDir.size() - 1] != '/') {
        outDir += '/';
    }
    param.outDir = outDir;
    abortIfCannotCreateFileInDir(param.outDir, "plb-checkfile.txt");

    document["output"]["statIter"].read(param.statIter);
    PLB_ASSERT(param.statIter > 0)
    document["output"]["outIter"].read(param.outIter);
    PLB_ASSERT(param.outIter > 0)
    document["output"]["computeAverages"].read(param.computeAverages);

    document["output"]["minOutputLevel"].read(param.minOutputLevel);
    document["output"]["maxOutputLevel"].read(param.maxOutputLevel);
    PLB_ASSERT(param.minOutputLevel <= param.maxOutputLevel)

    document["output"]["outputInDomain"].read(param.outputInDomain);
    if (param.outputInDomain) {
        std::vector<T> x, y;
        document["output"]["outputDomain"]["x"].read(x);
        PLB_ASSERT(x.size() == 2 && x[1] > x[0])
        document["output"]["outputDomain"]["y"].read(y);
        PLB_ASSERT(y.size() == 2 && y[1] > y[0])
        param.outputRect.lowerLeftCorner[0] = x[0];
        param.outputRect.lowerLeftCorner[1] = y[0];
        param.outputRect.upperRightCorner[0] = x[1];
        param.outputRect.upperRightCorner[1] = y[1];
    }

    document["output"]["cpIter"].read(param.cpIter);
    document["output"]["abIter"].read(param.abIter);
    PLB_ASSERT(param.abIter > 0)
    document["output"]["abortFileName"].read(param.abortFileName);
    document["output"]["xmlContinueFileName"].read(param.xmlContinueFileName);
    document["output"]["baseFileName"].read(param.baseFileName);
    document["output"]["useParallelIO"].read(param.useParallelIO);

    param.abortFileName = param.outDir + param.abortFileName;
    param.xmlContinueFileName = param.outDir + param.xmlContinueFileName;
    param.baseFileName = param.outDir + param.baseFileName;
}

void createQuadtreeGridStructure(SimulationParameters &param)
{
    // Default parameters for the octree grid generation.

    bool useSamples = false;
    plint numSamples = -1;
    plint maxIter = 100;
    bool removeBlocks = true;
    bool fineToCoarse = true;
    int numLevelsToGroupBlocks = 2;
    int numLevelsToGroupOverlaps = -1;
    bool strongGrouping = true;
    bool verbose = true;
    bool stlOutput = true;
    std::string stlBaseName = "quadtree";
    bool xPeriodic = false;
    bool yPeriodic = false;
    T gridDensityScaleFactor = (T)1;

    QuadtreeGridGenerator<T> quadtreeGridGenerator(
        param.fullDomain, param.gridDensityFunctionFile, (int)param.minLeafLevel,
        (int)param.maxLeafLevel, param.nBlock, global::mpi().getSize(), xPeriodic, yPeriodic,
        gridDensityScaleFactor, useSamples, numSamples, maxIter, removeBlocks, fineToCoarse,
        numLevelsToGroupBlocks, numLevelsToGroupOverlaps, strongGrouping, param.outDir, verbose,
        stlOutput, stlBaseName);

    param.qgs = quadtreeGridGenerator.generateQuadtreeGridStructure();
    param.fullDomain = quadtreeGridGenerator.getFullDomain();
    param.dxFinest = quadtreeGridGenerator.getDxFinestLevel();

    param.qgs.writeXML(quadtreeGridGenerator.getOutDir() + "quadtreeGridStructure.xml");

    {
        XMLwriter gridInfoXML;
        Array<T, 4> fullDomain(
            quadtreeGridGenerator.getFullDomain().x0(), quadtreeGridGenerator.getFullDomain().x1(),
            quadtreeGridGenerator.getFullDomain().y0(), quadtreeGridGenerator.getFullDomain().y1());
        gridInfoXML["fullDomain"].set<T, 4>(fullDomain);
        gridInfoXML["dxFinestLevel"].set(quadtreeGridGenerator.getDxFinestLevel());
        gridInfoXML.print(quadtreeGridGenerator.getOutDir() + "quadtreeGridInfo.xml");
    }
}

Box2D computeOutputDomain(SimulationParameters const &param, Rect<T> const &outputRect, plint level)
{
    T dx = param.dxFinest * (T)util::intTwoToThePower(int(param.finestLevel - level));
    Box2D outputBox;
    outputBox.x0 = (plint)toLB(outputRect.x0(), 0, dx, param.physicalLocation);
    outputBox.x1 = (plint)toLB(outputRect.x1(), 0, dx, param.physicalLocation) + (plint)1;
    outputBox.y0 = (plint)toLB(outputRect.y0(), 1, dx, param.physicalLocation);
    outputBox.y1 = (plint)toLB(outputRect.y1(), 1, dx, param.physicalLocation) + (plint)1;
    return (outputBox);
}

void computeAllOutputDomains(SimulationParameters &param)
{
    std::vector<Rect<T>> outputRects;
    if (param.outputInDomain) {
        outputRects.push_back(param.outputRect);
        param.outputDomainNames.emplace_back("domain");
    }

    std::vector<plint> domainExistsInNumLevels(outputRects.size(), 0);
    for (plint iLevel = param.minOutputLevel; iLevel <= param.maxOutputLevel; iLevel++) {
        std::vector<Box2D> outputDomainsAtLevel;
        for (plint iRect = 0; iRect < (plint)outputRects.size(); iRect++) {
            Box2D outputDomain =
                computeOutputDomain(param, outputRects[iRect], param.minOutputLevel);
            if (iLevel != param.minOutputLevel) {
                outputDomain = outputDomain.multiply(
                    util::intTwoToThePower(int(iLevel - param.minOutputLevel)));
                // outputDomain.x1--;
                // outputDomain.y1--;
            }
            if (outputDomain.getNx() <= 0 || outputDomain.getNy() <= 0) {
                outputDomain = Box2D(-1, -1, -1, -1);
            } else {
                domainExistsInNumLevels[iRect] += 1;
            }
            outputDomainsAtLevel.push_back(outputDomain);
        }
        PLB_ASSERT(param.outputDomainNames.size() == outputDomainsAtLevel.size())
        param.outputDomains[iLevel] = outputDomainsAtLevel;
    }
    for (plint iRect = 0; iRect < (plint)outputRects.size(); iRect++) {
        PLB_ASSERT(domainExistsInNumLevels[iRect] != 0)
    }
}

void calculateDerivedSimulationParameters(SimulationParameters &param)
{
    // Derived quantities.

    param.smallEnvelopeWidth = 1;
    param.mediumEnvelopeWidth = 2;
    param.largeEnvelopeWidth = 4;
    param.fileNamePadding = 8;
    param.saveDynamicContent = true;

    plint numLevels = param.qgs.getNumLevels();
    PLB_ASSERT(numLevels >= 1)
    param.finestLevel = numLevels - 1;
    if (param.minOutputLevel < 0) {
        param.minOutputLevel = 0;
    }
    if (param.maxOutputLevel > param.finestLevel) {
        param.maxOutputLevel = param.finestLevel;
    }

    param.dxCoarsest = param.dxFinest * (T)util::intTwoToThePower((int)param.finestLevel);
    param.dtFinest = (param.u_LB / param.u_Ref) * param.dxFinest;
    param.dtCoarsest = param.dtFinest * (T)util::intTwoToThePower((int)param.finestLevel);

    for (plint iWall = 0; iWall < param.numWalls; iWall++) {
        param.startIds.push_back((plint)param.vertices.size());
        auto &wall = param.walls[iWall];
        wall.toLB(param.dxFinest, param.dtFinest);
        auto numVertices = wall.vertices0.size();
        param.vertices.insert(param.vertices.end(), wall.vertices0.begin(), wall.vertices0.end());
        param.lengths.insert(param.lengths.end(), wall.lengths.begin(), wall.lengths.end());
        param.flags.insert(param.flags.end(), numVertices, (int)iWall);
    }

    //    param.mountPointLB = ((T)1.0 / param.dxFinest) * (param.mountPoint -
    //    param.physicalLocation);

    param.rho_LB = 1.0;
    param.inletVelocity_LB =
        Array<T, 2>(param.inletVelocity * param.dtFinest / param.dxFinest, (T)0);
    //    param.amplLB = param.ampl / param.dxFinest;
    //    param.freqLB = param.freq * param.dtFinest;

    param.omega.resize(numLevels);
    for (plint iLevel = 0; iLevel < numLevels; iLevel++) {
        T dx = param.dxFinest * (T)util::intTwoToThePower(int(param.finestLevel - iLevel));
        T dt = param.dtFinest * (T)util::intTwoToThePower(int(param.finestLevel - iLevel));
        T nu_LB = param.nu * dt / (dx * dx);
        param.omega[iLevel] = (T)1 / (DESCRIPTOR<T>::invCs2 * nu_LB + (T)0.5);
    }

    //    FileName fileName(param.movingBoundaryFileName);
    //    param.surfaceName = fileName.getName();

    computeAllOutputDomains(param);
}

void printSimulationParameters(SimulationParameters const &param)
{
    pcout << "inletVelocity = " << param.inletVelocity << std::endl;
    pcout << "outflowBcType = " << param.outflowBcType << std::endl;

    for (int iZone = 0; iZone < 4; iZone++) {
        pcout << "spongeWidths[" << iZone << "] = " << param.spongeWidths[iZone] << std::endl;
    }

    pcout << "precision = "
          << (param.precision == FLT
                  ? "FLT"
                  : (param.precision == DBL ? "DBL" : (param.precision == LDBL ? "LDBL" : "INF")))
          << std::endl;
    pcout << "L_Ref = " << param.L_Ref << std::endl;
    pcout << "u_Ref = " << param.u_Ref << std::endl;
    pcout << "u_LB = " << param.u_LB << std::endl;
    pcout << "maxIter = " << param.maxIter << std::endl;

    pcout << "rho = " << param.rho << std::endl;
    pcout << "nu = " << param.nu << std::endl;
    pcout << "ambientPressure = " << param.ambientPressure << std::endl;

    pcout << "outDir = " << param.outDir << std::endl;
    pcout << "statIter = " << param.statIter << std::endl;
    pcout << "outIter = " << param.outIter << std::endl;

    pcout << "computeAverages = " << (param.computeAverages ? "true" : "false") << std::endl;
    if (param.computeAverages) {
        pcout << "avgIter = " << param.avgIter << std::endl;
    }

    pcout << "cpIter = " << param.cpIter << std::endl;
    pcout << "abIter = " << param.abIter << std::endl;
    pcout << "abortFileName = " << param.abortFileName << std::endl;
    pcout << "xmlContinueFileName = " << param.xmlContinueFileName << std::endl;
    pcout << "baseFileName = " << param.baseFileName << std::endl;
    pcout << "useParallelIO = " << (param.useParallelIO ? "true" : "false") << std::endl;

    pcout << "finestLevel = " << param.finestLevel << std::endl;

    pcout << "inletVelocity_LB = [" << param.inletVelocity_LB[0] << ", "
          << param.inletVelocity_LB[1] << "]" << std::endl;
    pcout << "Re = " << param.u_Ref * param.L_Ref / param.nu << std::endl;
    pcout << "omegaFinest = " << param.omega[param.finestLevel] << std::endl;
    pcout << "tauFinest = " << (T)1 / param.omega[param.finestLevel] << std::endl;
    pcout << "omegaCoarsest = " << param.omega[0] << std::endl;
    pcout << "tauCoarsest = " << (T)1 / param.omega[0] << std::endl;
    pcout << "dxFinest = " << param.dxFinest << std::endl;
    pcout << "dtFinest / dxFinest = " << param.dtFinest / param.dxFinest << std::endl;
    pcout << "dtFinest / (dxFinest * dxFinest) = "
          << param.dtFinest / (param.dxFinest * param.dxFinest) << std::endl;
    pcout << "physicalLocation = (" << param.physicalLocation[0] << ", "
          << param.physicalLocation[1] << ")" << std::endl;
    pcout << "incompressibleModel = " << (param.incompressibleModel ? "true" : "false")
          << std::endl;
    pcout << std::endl;
}
void readiboundary(
    std::vector<Array<T, 2>> &vertices_, std::vector<T> &lengths_, std::ifstream &ifile_,
    T finestDx)
{
    Array<T, 2> ibdot1, ibdot2;
    T tmp;
    ifile_ >> ibdot1[0] >> ibdot1[1];
    while (ifile_.good()) {
        ifile_ >> ibdot2[0] >> ibdot2[1];
        vertices_.push_back((ibdot1 + ibdot2) / 2.0 / finestDx);
        tmp = sqrt(pow((ibdot2[0] - ibdot1[0]), 2) + pow((ibdot2[1] - ibdot1[1]), 2));
        lengths_.push_back(tmp / finestDx);
        std::swap(ibdot1, ibdot2);
    }
}

class CurveVelocity {
public:
    explicit CurveVelocity(SimulationParameters &param_) : param(param_) { }
    Array<T, 2> operator()(pluint id) const
    {
        plint iWall = 0;
        for (; iWall < param.numWalls; iWall++) {
            plint startId = param.startIds[iWall];
            plint numVertices = param.walls[iWall].numVertices;
            if ((plint)id >= startId && (plint)id < startId + numVertices) {
                break;
            }
        }
        return param.walls[iWall].getVelocity(param.vertices[id]);
        //        Array<T, 2> velocity;
        //        velocity[0] = 0.0;
        //        velocity[1] = 2 * pi * param.freqLB * param.amplLB
        //                      * std::sin(2 * pi * param.freqLB * (T)param.timeLB);
        //        return velocity;
    }

private:
    SimulationParameters &param;
};

template <typename T, template <typename U> class Descriptor>
class UpdateMovingWallFunction2D : public BoxProcessingFunctional2D {
public:
    explicit UpdateMovingWallFunction2D(SimulationParameters &param_) : param(param_)
    {
        prev = -1;
    }

    void processGenericBlocks(
        [[maybe_unused]] Box2D domain, std::vector<AtomicBlock2D *> fields) override
    {
        if (!param.mutex) {
            param.mutex = true;
            BlockLattice2D<T, Descriptor> &lattice =
                *dynamic_cast<BlockLattice2D<T, Descriptor> *>(fields[0]);
            plint current = lattice.getTimeCounter().getTime();
            if (prev != current) {
                prev = current;
                param.timeLB = current + 1;
                for (plint iWall = 0; iWall < param.numWalls; iWall++) {
                    param.walls[iWall].updateState(current + 1);
                    plint numVertices = param.walls[iWall].numVertices;
                    plint startId = param.startIds[iWall];
                    for (plint iVertex = 0; iVertex < numVertices; iVertex++) {
                        plint id = iVertex + startId;
                        param.vertices[id] =
                            param.walls[iWall].getPosition(param.walls[iWall].vertices0[iVertex]);
                    }
                }
                //                auto &vertices = param.vertices;
                //                auto &vertices0 = param.vertices0;
                //                for (plint iVertex = 0; iVertex < (plint)vertices.size();
                //                iVertex++) {
                //                    vertices[iVertex][0] = vertices0[iVertex][0] +
                //                    param.mountPointLB[0]; vertices[iVertex][1] =
                //                        vertices0[iVertex][1]
                //                        - param.amplLB * std::cos(2 * pi * param.freqLB *
                //                        (T)current)
                //                        + param.mountPointLB[1];
                //                }
            }
            param.mutex = false;
        }
    }

    [[nodiscard]] UpdateMovingWallFunction2D<T, Descriptor> *clone() const override
    {
        return new UpdateMovingWallFunction2D<T, Descriptor>(*this);
    }

    void getTypeOfModification(std::vector<modif::ModifT> &modified) const override
    {
        modified[0] = modif::nothing;
        modified[1] = modif::nothing;
        modified[2] = modif::nothing;
    }

    [[nodiscard]] BlockDomain::DomainT appliesTo() const override
    {
        return BlockDomain::bulk;
    }

private:
    SimulationParameters &param;
    plint prev;
};

void createZones(
    SimulationParameters const &param, MultiBlockLattice2D<T, DESCRIPTOR> &lattice, plint level)
{
    T dx = param.dxFinest * (T)util::intTwoToThePower(int(param.finestLevel - level));
    Array<plint, 4> numSpongeCells;
    plint totalNumSpongeCells = 0;
    for (plint iZone = 0; iZone < 4; iZone++) {
        numSpongeCells[iZone] = util::roundToInt(param.spongeWidths[iZone] / dx);
        totalNumSpongeCells += numSpongeCells[iZone];
    }
    plint nx = util::roundToInt((param.fullDomain.x1() - param.fullDomain.x0()) / dx) + 1;
    plint ny = util::roundToInt((param.fullDomain.y1() - param.fullDomain.y0()) / dx) + 1;
    //    Box2D fullBox(0, nx - 1, 0, ny - 1);
    if (totalNumSpongeCells > 0) {
        pcout << "Generating viscosity sponge zone at level: " << level << std::endl;
        T bulkValue = param.omega[level];
        std::vector<MultiBlock2D *> args;
        args.push_back(&lattice);
        applyProcessingFunctional(
            new ViscositySpongeZone2D<T, DESCRIPTOR>(nx, ny, bulkValue, numSpongeCells),
            lattice.getBoundingBox(), args);
    }
}
void applyOuterBoundaryConditions(
    SimulationParameters const &param, MultiLevelCoupling2D<T, DESCRIPTOR, RESCALER> &lattices,
    OnLatticeBoundaryCondition2D<T, DESCRIPTOR> *bc)
{
    Box2D coarsestBoundingBox = lattices.getQgs().getClosedCover(0);
    for (plint iLevel = 0; iLevel <= param.finestLevel; iLevel++) {
        pcout << "Generating outer domain boundary conditions at level: " << iLevel << std::endl;
        MultiBlockLattice2D<T, DESCRIPTOR> &lattice = lattices.getLevel(iLevel);

        lattice.periodicity().toggleAll(false);

        Box2D boundingBox = coarsestBoundingBox.multiply(util::intTwoToThePower((int)iLevel));
        Box2D box = boundingBox;

        Box2D inlet(box.x0, box.x0, box.y0, box.y1);
        Box2D outlet(box.x1, box.x1, box.y0 + 1, box.y1 - 1);
        Box2D Bottom(box.x0 + 1, box.x1, box.y0, box.y0);
        Box2D Top(box.x0 + 1, box.x1, box.y1, box.y1);

        // Inlet boundary condition.

        // bc->setCBCConditionOnBlockBoundaries(lattice, boundingBox, inlet, boundary::cbc);

        bc->setVelocityConditionOnBlockBoundaries(
            lattice, boundingBox, inlet, boundary::dirichlet);

        Array<T, 2> velocity(param.inletVelocity_LB);
        setBoundaryVelocity(lattice, inlet, velocity);

        //        Array<T, 2> zero((T)0, (T)0);

        // Lateral boundary conditions.
        // bc->setCBCConditionOnBlockBoundaries(lattice, boundingBox, Bottom, boundary::cbc);
        bc->setVelocityConditionOnBlockBoundaries(
            lattice, boundingBox, inlet, boundary::dirichlet);
        setBoundaryVelocity(lattice, Bottom, velocity);

        // bc->setCBCConditionOnBlockBoundaries(lattice, boundingBox, Top, boundary::cbc);
        bc->setVelocityConditionOnBlockBoundaries(
            lattice, boundingBox, inlet, boundary::dirichlet);
        setBoundaryVelocity(lattice, Top, velocity);

        // Outlet boundary condition.

        if (param.outflowBcType == 0) {
            bc->setVelocityConditionOnBlockBoundaries(
                lattice, boundingBox, outlet, boundary::dirichlet);
            setBoundaryVelocity(lattice, outlet, velocity);
        } else if (param.outflowBcType == 1) {
            bc->setPressureConditionOnBlockBoundaries(
                lattice, boundingBox, outlet, boundary::dirichlet);
            setBoundaryVelocity(lattice, outlet, velocity);
        } else if (param.outflowBcType == 2) {
            bc->setVelocityConditionOnBlockBoundaries(
                lattice, boundingBox, outlet, boundary::neumann);
            setBoundaryVelocity(lattice, outlet, velocity);
        } else if (param.outflowBcType == 3) {
            bc->setCBCConditionOnBlockBoundaries(lattice, boundingBox, outlet, boundary::cbc);
            setBoundaryVelocity(lattice, outlet, velocity);
        }
        setBoundaryDensity(lattice, box, param.rho_LB);
    }
}

void initializeSimulation(
    SimulationParameters const &param, bool continueSimulation, plint &iniIter,
    MultiLevelCoupling2D<T, DESCRIPTOR, RESCALER> &lattices,
    std::vector<MultiBlock2D *> &checkpointBlocks)
{
    if (!continueSimulation) {
        for (plint iLevel = 0; iLevel <= param.finestLevel; iLevel++) {
            Array<T, 2> velocity(param.inletVelocity_LB);

            MultiBlockLattice2D<T, DESCRIPTOR> &lattice = lattices.getLevel(iLevel);
            initializeAtEquilibrium(lattice, lattice.getBoundingBox(), param.rho_LB, velocity);
            lattice.initialize();
        }

        // We do NOT want to call internal data processors here...
        lattices.initialize();
        lattices.initializeTensorFields();
    } else {
        pcout << std::endl;
        pcout << "Reading state of the simulation from file: " << param.xmlContinueFileName
              << std::endl;
        loadState(checkpointBlocks, iniIter, param.saveDynamicContent, param.xmlContinueFileName);
        for (plint iLevel = 0; iLevel <= param.finestLevel; iLevel++) {
            MultiBlockLattice2D<T, DESCRIPTOR> &lattice = lattices.getLevel(iLevel);
            plint iniIterAtLevel = iniIter * util::intTwoToThePower((int)iLevel);
            lattice.resetTime(iniIterAtLevel);
        }
        lattices.initializeTensorFields();
        // lattices.initialize();
    }
    pcout << std::endl;
}

void writeResults(
    SimulationParameters const &param, MultiLevelCoupling2D<T, DESCRIPTOR, RESCALER> &lattices,
    plint iter)
{
    bool crop = false;
    for (plint iDomain = 0; iDomain < (plint)param.outputDomainNames.size(); iDomain++) {
        std::string fname =
            param.timeDir + createFileName(param.outputDomainNames[iDomain] + "_", iter, param.fileNamePadding);
        SparseVtkImageOutput2D sparseOut(fname);

        std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> density = computeDensity(
            lattices, param.outputDomains.find(param.maxOutputLevel)->second[iDomain],
            param.maxOutputLevel, crop);

        std::unique_ptr<MultiLevelTensorField2D<T, 2>> velocities = computeVelocity(
            lattices, param.outputDomains.find(param.maxOutputLevel)->second[iDomain],
            param.maxOutputLevel);

        std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, 2>> velocity = exportForOutput(
            *velocities, param.outputDomains.find(param.maxOutputLevel)->second[iDomain],
            param.maxOutputLevel, crop);

        std::unique_ptr<MultiLevelScalarField2D<T>> vorticities = computeVorticity(
            *velocities, param.outputDomains.find(param.maxOutputLevel)->second[iDomain],
            param.maxOutputLevel);

        std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> vorticity = exportForOutput(
            *vorticities, param.outputDomains.find(param.maxOutputLevel)->second[iDomain],
            param.maxOutputLevel, crop);

        std::unique_ptr<MultiLevelTensorField2D<T, SymmetricTensorImpl<T, 2>::n>> S= computeStrainRate(
            *velocities, param.outputDomains.find(param.maxOutputLevel)->second[iDomain],
            param.maxOutputLevel);

        std::unique_ptr<MultiLevelScalarField2D<T>> qCriterions = computeQcriterion(
            *vorticities, *S, param.outputDomains.find(param.maxOutputLevel)->second[iDomain],
            param.maxOutputLevel);

        std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>>  qCriterion = exportForOutput(
            *qCriterions, param.outputDomains.find(param.maxOutputLevel)->second[iDomain],
            param.maxOutputLevel, crop);

            for (plint iLevel = param.minOutputLevel; iLevel <= param.maxOutputLevel; iLevel++) {
            T dx = param.dxFinest * (T)util::intTwoToThePower(int(param.finestLevel - iLevel));
            T dt = param.dtFinest * (T)util::intTwoToThePower(int(param.finestLevel - iLevel));

            T pressureScale = param.rho * (dx * dx) / (dt * dt) * DESCRIPTOR<T>::cs2;
            T pressureOffset = param.ambientPressure - param.rho_LB * pressureScale;

            Group2D vtkGroup;
            // You can add scalar- and tensor-fields to the group with the usual "group.add()". The
            // advantage of addTransform is that is also converts the type to float and multiplies
            // by a scale factor (and adds an offset).
            addTransform<T, float, 2>(
                vtkGroup, velocity->getLevel(iLevel), "velocity", float(dx / dt));
            addTransform<T, float>(
                vtkGroup, density->getLevel(iLevel), "pressure", float(pressureScale),
                float(pressureOffset));
            addTransform<T, float>(
                vtkGroup, vorticity->getLevel(iLevel), "Vorticity", float(1.0 / dt), 0);
            addTransform<T, float>(
                vtkGroup, qCriterion->getLevel(iLevel), "qCriterion", float(1.0 / (dt*dt)), 0);

            // "pointData = true" is the usual VTK output. "pointData = false" inhibits
            // interpolations, and is useful for debugging.
            bool pointData = true;
            sparseOut.writeVtkBlock(vtkGroup, dx, param.physicalLocation, iLevel, pointData);
            // ... Add more data at different levels.
        }
    }
}

int main(int argc, char *argv[])
{
    plbInit(&argc, &argv);

    std::cout.precision(10);
    std::scientific(std::cout);

    // Command-line arguments

    if (argc != 2 && argc != 3) {
        pcerr << "Usage: " << argv[0] << " xml-input-file-name [restart]" << std::endl;
        exit(1);
    }

    std::string xmlInputFileName;
    xmlInputFileName = std::string(argv[1]);
    abortIfCannotOpenFileForReading(xmlInputFileName);

    bool continueSimulation = false;
    if (argc == 3) {
        std::string cmd(argv[2]);
        if (cmd == "restart") {
            continueSimulation = true;
        }
    }

    int nproc = global::mpi().getSize();

    // global::mpi().barrier();
    global::timer("init").start();

    // Set the simulation parameters.

    SimulationParameters param;

    readUserDefinedSimulationParameters(xmlInputFileName, param);

    // 生成时间文件夹名称（只在仿真启动时执行一次）
    auto now = std::chrono::system_clock::now();
    std::time_t now_time = std::chrono::system_clock::to_time_t(now);
    std::tm local_time;
    localtime_r(&now_time, &local_time);  // 线程安全的时间转换
    char time_folder[20];
    std::strftime(time_folder, sizeof(time_folder), "%Y%m%d_%H%M%S", &local_time);
    param.timeDir = param.outDir + std::string(time_folder) + "/";  // 拼接完整路径

    // 创建时间文件夹（如果不存在）
    if (!std::filesystem::exists(param.timeDir)) {
        std::filesystem::create_directory(param.timeDir);
    }

    if (continueSimulation) {
        abortIfCannotOpenFileForReading(param.xmlContinueFileName);
    }

    createQuadtreeGridStructure(param);
    calculateDerivedSimulationParameters(param);

    global::directories().setOutputDir(param.outDir);
    global::IOpolicy().activateParallelIO(param.useParallelIO);

    if (nproc != param.qgs.getNumProcesses()) {
        pcerr << "The number of processes used is not the same as the one provided in the "
                 "grid-structure files."
              << std::endl;
        exit(1);
    }

    // The "order" is about how Palabos rescales the populations. For now, we work at order 0.
    // RESCALER means: we use convective scaling,
    // Palabos scales only the populations and no external scalars, and
    // this works for BGK but not for MRT.
    plint order = 0;

    pcout << std::endl;
    pcout << "Generating the lattices." << std::endl;

    //    MultiLevelCoupling2D<T, DESCRIPTOR, RESCALER> lattices(
    //        param.qgs,
    //        new ConsistentSmagorinskyCompleteRegularizedBGKdynamics<T, DESCRIPTOR>(
    //            param.omega[0], 0.14),
    //        order);

    //    MultiLevelCoupling2D<T, DESCRIPTOR, RESCALER> lattices(
    //        param.qgs, new BGKdynamics<T, DESCRIPTOR>(param.omega[0]), order);
    MultiLevelCoupling2D<T, DESCRIPTOR, RESCALER> lattices(
        param.qgs, new CompleteRegularizedBGKdynamics<T, DESCRIPTOR>(param.omega[0]), order);
    pcout << "CompleteRegularizedBGKdynamics" << std::endl;
    param.incompressibleModel = false;
    // Prepare files.
    std::string fName = param.outDir + param.surfaceName + "BlockConfig.txt";
    plint totalCells = 0;
    plb::plb_ofstream of1(fName.c_str());
    for (plint iLevel = 0; iLevel < lattices.getNumLevels(); iLevel++) {
        plint nx, ny;
        plint numBlocks;
        plint numAllocatedCells;
        Box2D smallest, largest;
        std::stringstream blockInfo;
        getMultiBlockInfo(
            lattices.getLevel(iLevel), nx, ny, numBlocks, smallest, largest, numAllocatedCells);
        totalCells += numAllocatedCells;
        blockInfo << "Info for lattice at level: " << iLevel << std::endl;
        blockInfo << "Size of the multi-block:     " << nx << "-by-" << ny << std::endl;
        blockInfo << "Number of atomic-blocks:     " << numBlocks << std::endl;
        blockInfo << "Smallest atomic-block:       " << smallest.getNx() << "-by-"
                  << smallest.getNy() << std::endl;
        blockInfo << "Largest atomic-block:        " << largest.getNx() << "-by-" << largest.getNy()
                  << std::endl;
        blockInfo << "Number of allocated cells:   " << (double)numAllocatedCells / 1.e6
                  << " million" << std::endl;
        blockInfo << "Fraction of allocated domain: "
                  << (double)numAllocatedCells / (double)(nx * ny) * 100 << " percent" << std::endl;

        pcout << blockInfo.str() << std::endl;
        of1 << blockInfo.str() << std::endl;
    }
    pcout << "Total Number of allocated cells:      " << totalCells << std::endl;
    of1 << "Total Number of allocated cells:      " << totalCells << std::endl;

    // Immersed circle curve.
    pcout << "Creating the immersed boundary curve." << std::endl;
    // The immersed boundary method needs a set of vertices and a set of lengths
    // that correspond to each vertex. These vertices and lengths describe the
    // time dependent geometry of the curve at each time step.
    //    abortIfCannotOpenFileForReading(param.movingBoundaryFileName);
    //    std::ifstream ifile(param.movingBoundaryFileName, std::ostream::in);
    //    readiboundary(param.vertices0, param.lengths, ifile, param.dxFinest);
    //    param.vertices = param.vertices0;

    MultiBlockLattice2D<T, DESCRIPTOR> &latticeFinest =
        lattices.getLevel(lattices.getNumLevels() - 1);
    MultiScalarField2D<T> *rhoBar =
        generateMultiScalarField<T>((MultiBlock2D &)latticeFinest, param.largeEnvelopeWidth)
            .release();
    rhoBar->toggleInternalStatistics(false);

    MultiTensorField2D<T, 2> *j =
        generateMultiTensorField<T, 2>((MultiBlock2D &)latticeFinest, param.largeEnvelopeWidth)
            .release();
    j->toggleInternalStatistics(false);

    auto *container = new MultiContainerBlock2D((MultiBlock2D &)*rhoBar);

    std::vector<MultiBlock2D *> rhoBarJarg;
    rhoBarJarg.push_back(&latticeFinest);
    rhoBarJarg.push_back(rhoBar);
    rhoBarJarg.push_back(j);

    integrateProcessingFunctional(
        new BoxRhoBarJfunctional2D<T, DESCRIPTOR>(), latticeFinest.getBoundingBox(), latticeFinest,
        rhoBarJarg, 0);

    integrateProcessingFunctional(
        new UpdateMovingWallFunction2D<T, DESCRIPTOR>(param), latticeFinest.getBoundingBox(),
        latticeFinest, rhoBarJarg, 1);

    std::vector<MultiBlock2D *> args;
    plint pl = 2;

    static std::vector<Array<T, 2>> dummyNormals;
    args.resize(0);
    args.push_back(container);
    integrateProcessingFunctional(
        new InstantiateImmersedWallDataWithIndexedTagging2D<T>(
            param.vertices, param.lengths, param.flags),
        container->getBoundingBox(), latticeFinest, args, pl);
    pl++;

    for (plint i = 0; i < param.ibIter; i++) {
        args.resize(0);
        args.push_back(rhoBar);
        args.push_back(j);
        args.push_back(container);
        integrateProcessingFunctional(
            new IndexedInamuroIteration2D<T, CurveVelocity>(
                CurveVelocity(param), 1.0 / param.omega[param.numLevels - 1], true),
            rhoBar->getBoundingBox(), latticeFinest, args, pl);
        pl++;
    }

    integrateProcessingFunctional(
        new ExternalRhoJcollideAndStream2D<T, DESCRIPTOR>(), container->getBoundingBox(),
        latticeFinest, rhoBarJarg, pl);

    printSimulationParameters(param);

    if (!continueSimulation) {
        pcout << "Generating outer domain zones." << std::endl;
        for (plint iLevel = 0; iLevel <= param.finestLevel; iLevel++) {
            createZones(param, lattices.getLevel(iLevel), iLevel);
        }
    }

    //        OnLatticeBoundaryCondition2D<T, DESCRIPTOR> *bc =
    //            createLocalBoundaryCondition2D<T, DESCRIPTOR>();

    OnLatticeBoundaryCondition2D<T, DESCRIPTOR> *bc =
        createEquilibriumBoundaryCondition2D<T, DESCRIPTOR>();

    applyOuterBoundaryConditions(param, lattices, bc);

    // Initialization.

    std::vector<MultiBlock2D *> checkpointBlocks;

    for (plint iLevel = 0; iLevel <= param.finestLevel; iLevel++) {
        checkpointBlocks.push_back(&lattices.getLevel(iLevel));
    }

    plint iniIter = 0;

    initializeSimulation(param, continueSimulation, iniIter, lattices, checkpointBlocks);

    // Use "collideAndStream" at all levels except the finest one, at
    // which "executeInternalProcessors" is used instead.
    std::map<plint, bool> useExecuteInternalProcessors;
    for (plint iLevel = 0; iLevel < param.finestLevel; iLevel++) {
        useExecuteInternalProcessors[iLevel] = false;
    }
    useExecuteInternalProcessors[param.finestLevel] = true;

    // integration of point measures and creation of output files if needed
    std::vector<std::vector<plint>> ids;
    std::vector<plb_ofstream *> probesFileNames(param.finestLevel + 1);
    std::vector<std::vector<std::vector<T>>> results(param.finestLevel + 1);
    const plint statsId = -200;

    bool computeStats = false;

    // Prepare files.
    std::vector<FILE *> fpForces(param.numWalls);
    if (global::mpi().isMainProcessor()) {
        plint numDigits = util::val2str(param.numWalls).length();
        for (plint iWall = 0; iWall < param.numWalls; iWall++) {
            std::string fileName;
            if (param.numWalls != 1) {
                fileName =
                    createFileName(param.outDir + "total_force_on_surface_", iWall, numDigits + 1)
                    + ".txt";
            } else {
                fileName = param.outDir + "total_force_on_surface.txt";
            }
            fpForces[iWall] = fopen(fileName.c_str(), continueSimulation ? "a" : "w");
            fprintf(fpForces[iWall], "time,Fx,Fy,M,Sx,Sy,orient,Vx,Vy,velR\n");
            PLB_ASSERT(fpForces[iWall] != 0);
        }
    }

    // Starting iterations.
    global::timer("init").stop();

    pcout << "The full initialization phase took " << global::timer("init").getTime()
          << " seconds on " << nproc << " processes." << std::endl;
    pcout << std::endl;

    pcout << "Starting simulation." << std::endl;
    pcout << std::endl;
    bool stopExecution;
    bool checkForErrors = true;
    plint iter = iniIter;

    std::vector<std::ofstream> forceFile;  // 在函数开头或类成员中声明
    // 按照翼的数量命名不同的文件名
    // 若为重启仿真，以追加模式打开；否则以覆盖模式创建
    if (global::mpi().isMainProcessor()) {
        forceFile.resize(param.numWalls);
        for (plint iWall = 0; iWall < param.numWalls; iWall++) {
            // 将文件放入与writeResults相同的目录中

            std::string filename = param.timeDir + "Force" + std::to_string(iWall + 1) + ".txt"; // Force1.txt, Force2.txt...
            std::ios_base::openmode mode = continueSimulation ? std::ios::app : std::ios::out;
            forceFile[iWall].open(filename, mode);
            // 若为新文件，写入表头
            if (!continueSimulation) {
                forceFile[iWall] << "t, force_x, force_y, torque, velR, velT_x, velT_y, disR, dis_x, dis_y," << std::endl;
            }
        }
    }

    std::vector<plint> extProcFunIds;
    auto TLB =
        plint(param.walls[0].modes[2].period / util::twoToThePower((int)param.numLevels - 1));

    T newMaxTime = 0;
    for (auto& wall : param.walls) {
        for (auto& mode : wall.modes) {
            if (mode.mode == extFILE) {
                // // 先读取文件获取最大时间（不更新数据）
                T fileMaxLBTime = mode.getMaxTime();
                newMaxTime = std::max(newMaxTime, fileMaxLBTime);  // 取所有壁面的最大物理时间
            }
        }
    }
    // 更新目标时间和标志
    param.currentMaxTime = newMaxTime;
    plint targetIter = static_cast<plint>(param.currentMaxTime / 8);

    for (; iter < targetIter; iter++) {
        if (iter % param.statIter == 0 && iter != 0) {
            pcout << "At coarsest level iteration: " << iter
                  << ", t = " << (T)iter * param.dtCoarsest << std::endl;
            // Forces on immersed surfaces.
            T forceConversion = 2 * param.rho * (param.dxFinest * param.dxFinest * param.dxFinest)
                                / (param.dtFinest * param.dtFinest);
            for (plint iWall = 0; iWall < param.numWalls; iWall++) {
                Array<T, 2> force =
                    -reduceImmersedForce2D<T>(*container, (int)iWall) * forceConversion;
                Array<T, 2> center=param.walls[iWall].disT;
                T torque=-reduceImmersedTorque2D<T>(*container,center, (int)iWall) * forceConversion*param.dxFinest;
                if (param.numWalls != 1) {
                    pcout << "Force on surface " << iWall << ": ";
                } else {
                    pcout << "Force on surface: ";
                }
                pcout << "(" << force[0] << ", " << force[1] << ", " << torque<< ")" << std::endl;
                if (global::mpi().isMainProcessor()) {
                    auto t = (double)((T)iter * param.dtCoarsest);
                    center*=param.dxFinest;
                    T orient=param.walls[iWall].disR;
                    Array<T, 2> velT=param.walls[iWall].velT*param.dxFinest/param.dtFinest;
                    T velR=param.walls[iWall].velR/param.dxFinest;
//                    auto f0 = (double)force[0];
//                    auto f1 = (double)force[1];
                    fprintf(fpForces[iWall], "% .8e,% .8e,% .8e,% .8e,% .8e,% .8e,% .8e,% .8e,% .8e,% .8e"
                            , t, force[0], force[1],torque,center[0],center[1],orient,velT[0],velT[1],velR);
                    fflush(fpForces[iWall]);
                    auto& file = forceFile[iWall];
                    // 格式：时间t（科学计数法8位精度）、force_x、force_y、velT_x
                    file << std::scientific << std::setprecision(8)
                              << t << ","
                              << force[0] << ","
                              << force[1] << ","
                                << torque << ","
                                << velR << ","
                              << velT[0] << ","
                              << velT[1] << ","
                              << param.walls[iWall].disR << ","
                              << param.walls[iWall].disT[0] << ","
                             << param.walls[iWall].disT[1] << ","
                              << std::endl;
                    // 强制刷新缓冲区，确保数据实时写入
                    file.flush();
                }
            }
        }
        //
        //        // With grid-refinement, the order of the integration of data processors is
        //        different.
        //        // ExternalRhoJcollideAndStream3D is integrated at the end, and not at the
        //        beginning
        //        // of the cycle, as it happens in codes that do not use grid-refinement. This
        //        means
        //        // that in these cases the boundary conditions are imposed "before"
        //        collide-and-stream
        //        // in the cycle. So, the results are exported before the BCs are enforced, and
        //        this
        //        // might cause visualization problems.
        if (iter % param.outIter == 0) {
            pcout << "Output to disk at coarsest level iteration: " << iter
                  << ", t = " << (T)iter * param.dtCoarsest << std::endl;

            writeResults(param, lattices, iter);
        }

        if ((param.cpIter > 0 && iter % param.cpIter == 0 && iter != iniIter)
            || iter == param.maxIter - 1) {
            pcout << "Saving the state of the simulation at coarsest level iteration: " << iter
                  << std::endl;
            saveState(
                checkpointBlocks, iter, param.saveDynamicContent, param.xmlContinueFileName,
                param.baseFileName, param.fileNamePadding);
            pcout << std::endl;
        }

        if (iter % param.abIter == 0) {
            stopExecution = abortExecution(
                param.abortFileName, checkpointBlocks, iter, param.saveDynamicContent,
                param.xmlContinueFileName, param.baseFileName, param.fileNamePadding);

            if (stopExecution) {
                pcout << "Aborting execution at iteration: " << iter << std::endl;
                pcout << std::endl;
            }
        }

        global::timer("lb-iter").start();
        global::timer("solver").start();
        lattices.collideAndStream(
            0, useExecuteInternalProcessors, extProcFunIds, computeStats, statsId, ids, results);
        global::timer("solver").stop();
        global::timer("lb-iter").stop();

        if (checkForErrors) {
            abortIfErrorsOccurred();
            checkForErrors = false;
        }
    }

    if (global::mpi().isMainProcessor()) {
        for (plint iWall = 0; iWall < param.numWalls; iWall++) {
            fclose(fpForces[iWall]);
        }
    }

    pcout << "The " << iter - iniIter << " iterations at the coarsest level, took "
          << global::timer("solver").getTime() << " seconds on " << nproc << " processes."
          << std::endl;

    plb_ofstream summary("execution_summary.txt");
    summary << "Summary of execution of the solver: " << argv[0] << std::endl;
    summary << "Number of processes: " << nproc << std::endl;
    summary << "Total time of the initialization phase           : "
            << (double)global::timer("init").getTime() << " s" << std::endl;
    summary << "Total time of the pure solution phase (no output): "
            << (double)global::timer("solver").getTime() << " s" << std::endl;
    summary.close();

    return 0;
}
