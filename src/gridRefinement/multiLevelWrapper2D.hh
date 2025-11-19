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

/** \file
 * Helper functions for data analysis -- header file.
 */

#ifndef MULTI_LEVEL_WRAPPER_2D_HH
#define MULTI_LEVEL_WRAPPER_2D_HH

#include "dataProcessors/dataAnalysisFunctional2D.h"
#include "gridRefinement/dataAnalysisWrapper2D.h"
#include "gridRefinement/multiLevelWrapper2D.h"
#include "multiBlock/multiDataProcessorWrapper2D.h"

namespace plb {

inline bool doesIntersect(const MultiBlockManagement2D &mbManag, const Box2D &bb)
{
    std::map<plint, Box2D> const &bulks = mbManag.getSparseBlockStructure().getBulks();
    std::map<plint, Box2D>::const_iterator it = bulks.begin();
    for (; it != bulks.end(); ++it) {
        if (doesIntersect(it->second, bb)) {
            return true;
        }
    }
    return false;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
Box2D getConsistentDomainThroughLevels(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &iniDomain,
    plint levelOfDomain)
{
    if (levelOfDomain == 0)
        return iniDomain;

    plint minLevel = 1;
    for (plint iA = 1; iA <= levelOfDomain; ++iA) {
        if (doesIntersect(lattices.getLevel(iA).getMultiBlockManagement(), iniDomain)) {
            minLevel = iA;
            break;
        }
    }
    return iniDomain.divide(util::intTwoToThePower(levelOfDomain - minLevel));
}

template <class MBclass, class MLclass>
std::vector<MBclass *> extractLevel(std::vector<MLclass *> levels, plint iA)
{
    std::vector<MBclass *> mb;
    for (plint iL = 0; iL < (plint)levels.size(); ++iL) {
        mb.push_back(&levels[iL]->getLevel(iA));
    }
    return mb;
}

template <class MLclass>
plint getNumLevels(std::vector<MLclass *> fields)
{
    plint numLevels = fields[0]->getNumLevels();
    for (plint iA = 1; iA < (plint)fields.size(); ++iA) {
        PLB_ASSERT(
            numLevels == fields[iA]->getNumLevels()
            && "Number of levels must be equal among all fields")
    }
    return numLevels;
}

// ====================== BoxProcessingFunctional2D ====================== //
void applyProcessingFunctional(
    BoxProcessingFunctional2D *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevel2D *> &levels, plint numLevels)
{
    std::vector<std::vector<MultiBlock2D *> > blocksPerLevel(numLevels);
    for (plint iA = 0; iA < numLevels; ++iA) {
        for (plint iB = 0; iB < (plint)levels.size(); ++iB) {
            blocksPerLevel[iA].push_back(&(levels[iB]->getLevel(iA)));
        }
    }

    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(functional->clone(), currentDomain, blocksPerLevel[iA]);
    }
    delete functional;
}

void integrateProcessingFunctional(
    BoxProcessingFunctional2D *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevel2D *> &levels, plint numLevels, plint levelOfIntegration)
{
    std::vector<std::vector<MultiBlock2D *> > blocksPerLevel(numLevels);
    for (plint iA = 0; iA < numLevels; ++iA) {
        for (plint iB = 0; iB < (plint)levels.size(); ++iB) {
            blocksPerLevel[iA].push_back(&(levels[iB]->getLevel(iA)));
        }
    }

    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, blocksPerLevel[iA], levelOfIntegration);
    }
    delete functional;
}

void integrateProcessingFunctional(
    BoxProcessingFunctional2D *functional, Box2D domain, plint levelOfDomain, MultiLevel2D &actor,
    std::vector<MultiLevel2D *> levels, plint numLevels, plint levelOfIntegration)
{
    std::vector<std::vector<MultiBlock2D *> > blocksPerLevel(numLevels);
    for (plint iA = 0; iA < numLevels; ++iA) {
        for (plint iB = 0; iB < (plint)levels.size(); ++iB) {
            blocksPerLevel[iA].push_back(&(levels[iB]->getLevel(iA)));
        }
    }

    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, actor.getLevel(iA), blocksPerLevel[iA],
            levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_L ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_L<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices)
{
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(functional->clone(), currentDomain, lattices.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_L<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, plint levelOfIntegration)
{
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_LL ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor3> class Engine, typename V,
    template <typename W> class Descriptor2,
    template <typename V2, template <typename W2> class Descriptor4> class Engine2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LL<T, Descriptor, V, Descriptor2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices1,
    MultiLevelCoupling2D<V, Descriptor2, Engine2> &lattices2)
{
    PLB_ASSERT(
        lattices1.getNumLevels() == lattices2.getNumLevels()
        && "MultiLevelCoupling2D must have the save number of levels as the MultiLevelCoupling2D")

    for (plint iA = 0; iA < lattices1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, lattices1.getLevel(iA), lattices2.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor3> class Engine, typename V,
    template <typename W> class Descriptor2,
    template <typename V2, template <typename W2> class Descriptor4> class Engine2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LL<T, Descriptor, V, Descriptor2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices1,
    MultiLevelCoupling2D<V, Descriptor2, Engine2> &lattices2, plint levelOfIntegration)
{
    PLB_ASSERT(
        lattices1.getNumLevels() == lattices2.getNumLevels()
        && "MultiLevelCoupling2D must have the save number of levels as the MultiLevelCoupling2D")

    for (plint iA = 0; iA < lattices1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices1.getLevel(iA), lattices2.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_LS ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarField2D<T2> &scalarFields)
{
    PLB_ASSERT(
        lattices.getNumLevels() == scalarFields.getNumLevels()
        && "MultiLevelScalarField2D must have the save number of levels as the "
           "MultiLevelCoupling2D")
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        applyProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), scalarFields.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarField2D<T2> &scalarFields, plint levelOfIntegration)
{
    PLB_ASSERT(
        lattices.getNumLevels() == scalarFields.getNumLevels()
        && "MultiLevelScalarField2D must have the save number of levels as the "
           "MultiLevelCoupling2D")

    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), scalarFields.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_LS For Output ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarFieldForOutput2D<T2> &scalarFields)
{
    PLB_ASSERT(lattices.getNumLevels() == scalarFields.getNumLevels() 
        && "MultiLevelScalarFieldForOutput2D must have the save number of levels as the MultiLevelCoupling2D")
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        applyProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), scalarFields.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarFieldForOutput2D<T2> &scalarFields, plint levelOfIntegration)
{
    PLB_ASSERT(lattices.getNumLevels() == scalarFields.getNumLevels() && 
        "MultiLevelScalarFieldForOutput2D must have the save number of levels as the MultiLevelCoupling2D")

    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), scalarFields.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_LT ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T2, nDim> &tensorFields)
{
    PLB_ASSERT(
        lattices.getNumLevels() == tensorFields.getNumLevels()
        && "MultiLevelTensorField2D must have the save number of levels as the "
           "MultiLevelCoupling2D")
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), tensorFields.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T2, nDim> &tensorFields, plint levelOfIntegration)
{
    PLB_ASSERT(
        lattices.getNumLevels() == tensorFields.getNumLevels()
        && "MultiLevelTensorField2D must have the save number of levels as the "
           "MultiLevelCoupling2D")

    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), tensorFields.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_LT For Output ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensorFields)
{
    PLB_ASSERT(lattices.getNumLevels() == tensorFields.getNumLevels() && 
        "MultiLevelTensorFieldForOutput2D must have the save number of levels as the MultiLevelCoupling2D")
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), tensorFields.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensorFields, plint levelOfIntegration)
{
    PLB_ASSERT(lattices.getNumLevels() == tensorFields.getNumLevels() && 
        "MultiLevelTensorFieldForOutput2D must have the save number of levels as the MultiLevelCoupling2D")

    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), tensorFields.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

// ======================================================================= //
// ======================== SCALAR FIELD WRAPPERS ======================== //
// ======================================================================= //

// ====================== BoxProcessingFunctional2D_S ====================== //
template <typename T>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_S<T> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T> &scalarField)
{
    for (plint iA = 0; iA < scalarField.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(functional->clone(), currentDomain, scalarField.getLevel(iA));
    }
    delete functional;
}

template <typename T>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_S<T> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T> &scalarField, plint levelOfIntegration)
{
    for (plint iA = 0; iA < scalarField.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, scalarField.getLevel(iA), levelOfIntegration);
    }
    delete functional;
}

// ================ BoxProcessingFunctional2D_S For Output ================ //
template <typename T>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_S<T> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T> &scalarField)
{
    for (plint iA = 0; iA < scalarField.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(functional->clone(), currentDomain, scalarField.getLevel(iA));
    }
    delete functional;
}

template <typename T>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_S<T> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T> &scalarField, plint levelOfIntegration)
{
    for (plint iA = 0; iA < scalarField.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, scalarField.getLevel(iA), levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_SS ====================== //
template <typename T1, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_SS<T1, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T1> &scalarField1, MultiLevelScalarField2D<T2> &scalarField2)
{
    PLB_ASSERT(scalarField1.getNumLevels() == scalarField2.getNumLevels() && 
        "MultiLevelScalarField2D must have the save number of levels as the other MultiLevelScalarField2D")
    for (plint iA = 0; iA < scalarField1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, scalarField1.getLevel(iA),
            scalarField2.getLevel(iA));
    }
    delete functional;
}

template <typename T1, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_SS<T1, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T1> &scalarField1, MultiLevelScalarField2D<T2> &scalarField2,
    plint levelOfIntegration)
{
    PLB_ASSERT(scalarField1.getNumLevels() == scalarField2.getNumLevels() && 
        "MultiLevelScalarField2D must have the save number of levels as the other MultiLevelScalarField2D")

    for (plint iA = 0; iA < scalarField1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, scalarField1.getLevel(iA),
            scalarField2.getLevel(iA), levelOfIntegration);
    }
    delete functional;
}

// ================ BoxProcessingFunctional2D_SS For Output ================== //
template <typename T1, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_SS<T1, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T1> &scalarField1,
    MultiLevelScalarFieldForOutput2D<T2> &scalarField2)
{
    PLB_ASSERT(scalarField1.getNumLevels() == scalarField2.getNumLevels() && 
        "MultiLevelScalarFieldForOutput2D must have the save number of levels as the other MultiLevelScalarFieldForOutput2D")
    for (plint iA = 0; iA < scalarField1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, scalarField1.getLevel(iA),
            scalarField2.getLevel(iA));
    }
    delete functional;
}

template <typename T1, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_SS<T1, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T1> &scalarField1,
    MultiLevelScalarFieldForOutput2D<T2> &scalarField2, plint levelOfIntegration)
{
    PLB_ASSERT(scalarField1.getNumLevels() == scalarField2.getNumLevels() && 
        "MultiLevelScalarFieldForOutput2D must have the save number of levels as the other MultiLevelScalarFieldForOutput2D")

    for (plint iA = 0; iA < scalarField1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, scalarField1.getLevel(iA),
            scalarField2.getLevel(iA), levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_ST ====================== //
template <typename T1, typename T2, int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T1> &scalar, MultiLevelTensorField2D<T2, nDim> &tensor)
{
    PLB_ASSERT(scalar.getNumLevels() == tensor.getNumLevels() && 
        "MultiLevelScalarField2D must have the save number of levels as the MultiLevelTensorField2D")

    for (plint iA = 0; iA < scalar.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, scalar.getLevel(iA), tensor.getLevel(iA));
    }
    delete functional;
}

template <typename T1, typename T2, int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T1> &scalar, MultiLevelTensorField2D<T2, nDim> &tensor,
    plint levelOfIntegration)
{
    PLB_ASSERT(scalar.getNumLevels() == tensor.getNumLevels() && 
        "MultiLevelScalarField2D must have the save number of levels as the MultiLevelTensorField2D")

    for (plint iA = 0; iA < scalar.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, scalar.getLevel(iA), tensor.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_ST For Output ====================== //
template <typename T1, typename T2, int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T1> &scalar,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensor)
{
    PLB_ASSERT(scalar.getNumLevels() == tensor.getNumLevels() && 
        "MultiLevelScalarFieldForOutput2D must have the save number of levels as the MultiLevelTensorFieldForOutput2D")

    for (plint iA = 0; iA < scalar.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, scalar.getLevel(iA), tensor.getLevel(iA));
    }
    delete functional;
}

template <typename T1, typename T2, int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T1> &scalar,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensor, plint levelOfIntegration)
{
    PLB_ASSERT(scalar.getNumLevels() == tensor.getNumLevels() && 
        "MultiLevelScalarFieldForOutput2D must have the save number of levels as the MultiLevelTensorFieldForOutput2D")

    for (plint iA = 0; iA < scalar.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, scalar.getLevel(iA), tensor.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

// ====================== BoundedBoxProcessingFunctional2D_ST ====================== //
template <typename T1, typename T2, int nDim>
void applyProcessingFunctional(
    BoundedBoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelScalarField2D<T1> &scalar,
    MultiLevelTensorField2D<T2, nDim> &tensor, plint boundaryWidth)
{
    PLB_ASSERT(scalar.getNumLevels() == tensor.getNumLevels() &&
               "MultiLevelScalarField2D must have the save number of levels as the MultiLevelTensorField2D")

    for (plint iA = 0; iA < scalar.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, scalar.getLevel(iA), tensor.getLevel(iA),
            boundaryWidth);
    }
    delete functional;
}

template <typename T1, typename T2, int nDim>
void integrateProcessingFunctional(
    BoundedBoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelScalarField2D<T1> &scalar,
    MultiLevelTensorField2D<T2, nDim> &tensor, plint boundaryWidth, plint levelOfIntegration)
{
    PLB_ASSERT(scalar.getNumLevels() == tensor.getNumLevels() &&
               "MultiLevelScalarField2D must have the save number of levels as the MultiLevelTensorField2D")

    for (plint iA = 0; iA < scalar.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, scalar.getLevel(iA), tensor.getLevel(iA),
            boundaryWidth, levelOfIntegration);
    }
    delete functional;
}

// ====================== BoundedBoxProcessingFunctional2D_ST For Output ====================== //
template <typename T1, typename T2, int nDim>
void applyProcessingFunctional(
    BoundedBoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelScalarFieldForOutput2D<T1> &scalar,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensor, plint boundaryWidth)
{
    PLB_ASSERT(scalar.getNumLevels() == tensor.getNumLevels() &&
               "MultiLevelScalarFieldForOutput2D must have the save number of levels as the MultiLevelTensorFieldForOutput2D")

    for (plint iA = 0; iA < scalar.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, scalar.getLevel(iA), tensor.getLevel(iA),
            boundaryWidth);
    }
    delete functional;
}

template <typename T1, typename T2, int nDim>
void integrateProcessingFunctional(
    BoundedBoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelScalarFieldForOutput2D<T1> &scalar,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensor, plint boundaryWidth,
    plint levelOfIntegration)
{
    PLB_ASSERT(scalar.getNumLevels() == tensor.getNumLevels() &&
               "MultiLevelScalarFieldForOutput2D must have the save number of levels as the MultiLevelTensorFieldForOutput2D")

    for (plint iA = 0; iA < scalar.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, scalar.getLevel(iA), tensor.getLevel(iA),
            boundaryWidth, levelOfIntegration);
    }
    delete functional;
}

// ====================== ScalarFieldBoxProcessingFunctional2D ====================== //
template <typename T>
void applyProcessingFunctional(
    ScalarFieldBoxProcessingFunctional2D<T> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelScalarField2D<T> *> fields)
{
    plint numLevels = getNumLevels(fields);
    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain,
            extractLevel<MultiScalarField3D<T>, MultiLevelScalarField2D<T> >(fields, iA));
    }
    delete functional;
}

// ================= ScalarFieldBoxProcessingFunctional2D For Output ================ //
template <typename T>
void applyProcessingFunctional(
    ScalarFieldBoxProcessingFunctional2D<T> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelScalarFieldForOutput2D<T> *> fields)
{
    plint numLevels = getNumLevels(fields);
    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain,
            extractLevel<MultiScalarField3D<T>, MultiLevelScalarField2D<T> >(fields, iA));
    }
    delete functional;
}

template <typename T>
void integrateProcessingFunctional(
    ScalarFieldBoxProcessingFunctional2D<T> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelScalarField2D<T> *> fields, plint levelOfIntegration)
{
    plint numLevels = getNumLevels(fields);
    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain,
            extractLevel<MultiScalarField3D<T>, MultiLevelScalarField2D<T> >(fields, iA),
            levelOfIntegration);
    }
    delete functional;
}

// ======================================================================= //
// ======================== TENSOR FIELD WRAPPERS ======================== //
// ======================================================================= //

// ====================== BoxProcessingFunctional2D_TT ====================== //
template <typename T1, int nDim1, typename T2, int nDim2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorField2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorField2D<T2, nDim2> &tensorFields2)
{
    PLB_ASSERT(tensorFields1.getNumLevels() == tensorFields2.getNumLevels() && 
        "MultiLevelTensorField2D must have the save number of levels as the other MultiLevelTensorField2D")
    for (plint iA = 0; iA < tensorFields1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, tensorFields1.getLevel(iA),
            tensorFields2.getLevel(iA));
    }
    delete functional;
}

template <typename T1, int nDim1, typename T2, int nDim2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorField2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorField2D<T2, nDim2> &tensorFields2, plint levelOfIntegration)
{
    PLB_ASSERT(tensorFields1.getNumLevels() == tensorFields2.getNumLevels() && 
        "MultiLevelTensorField2D must have the save number of levels as the other MultiLevelTensorField2D")

    for (plint iA = 0; iA < tensorFields1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, tensorFields1.getLevel(iA),
            tensorFields2.getLevel(iA), levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_TT For Output ====================== //
template <typename T1, int nDim1, typename T2, int nDim2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorFieldForOutput2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorFieldForOutput2D<T2, nDim2> &tensorFields2)
{
    PLB_ASSERT(tensorFields1.getNumLevels() == tensorFields2.getNumLevels() && 
        "MultiLevelTensorFieldForOutput2D must have the save number of levels as the other MultiLevelTensorFieldForOutput2D")
    for (plint iA = 0; iA < tensorFields1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, tensorFields1.getLevel(iA),
            tensorFields2.getLevel(iA));
    }
    delete functional;
}

template <typename T1, int nDim1, typename T2, int nDim2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorFieldForOutput2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorFieldForOutput2D<T2, nDim2> &tensorFields2, plint levelOfIntegration)
{
    PLB_ASSERT(tensorFields1.getNumLevels() == tensorFields2.getNumLevels() && 
        "MultiLevelTensorFieldForOutput2D must have the save number of levels as the other MultiLevelTensorFieldForOutput2D")

    for (plint iA = 0; iA < tensorFields1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, tensorFields1.getLevel(iA),
            tensorFields2.getLevel(iA), levelOfIntegration);
    }
    delete functional;
}

// ====================== BoundedBoxProcessingFunctional2D_TT ====================== //
template <typename T1, int nDim1, typename T2, int nDim2>
void applyProcessingFunctional(
    BoundedBoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorField2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorField2D<T2, nDim2> &tensorFields2, plint boundaryWidth)
{
    PLB_ASSERT(tensorFields1.getNumLevels() == tensorFields2.getNumLevels() && 
        "MultiLevelTensorField2D must have the save number of levels as the other MultiLevelTensorField2D")
    for (plint iA = 0; iA < tensorFields1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, tensorFields1.getLevel(iA),
            tensorFields2.getLevel(iA), boundaryWidth);
    }
    delete functional;
}

template <typename T1, int nDim1, typename T2, int nDim2>
void integrateProcessingFunctional(
    BoundedBoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorField2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorField2D<T2, nDim2> &tensorFields2, plint boundaryWidth,
    plint levelOfIntegration)
{
    PLB_ASSERT(tensorFields1.getNumLevels() == tensorFields2.getNumLevels() && 
        "MultiLevelTensorField2D must have the save number of levels as the other MultiLevelTensorField2D")

    for (plint iA = 0; iA < tensorFields1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, tensorFields1.getLevel(iA),
            tensorFields2.getLevel(iA), boundaryWidth, levelOfIntegration);
    }
    delete functional;
}

// ====================== BoundedBoxProcessingFunctional2D_TT For Output ====================== //
template <typename T1, int nDim1, typename T2, int nDim2>
void applyProcessingFunctional(
    BoundedBoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorFieldForOutput2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorFieldForOutput2D<T2, nDim2> &tensorFields2, plint boundaryWidth)
{
    PLB_ASSERT(tensorFields1.getNumLevels() == tensorFields2.getNumLevels() && 
        "MultiLevelTensorFieldForOutput2D must have the save number of levels as the other MultiLevelTensorFieldForOutput2D")
    for (plint iA = 0; iA < tensorFields1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, tensorFields1.getLevel(iA),
            tensorFields2.getLevel(iA), boundaryWidth);
    }
    delete functional;
}

template <typename T1, int nDim1, typename T2, int nDim2>
void integrateProcessingFunctional(
    BoundedBoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorFieldForOutput2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorFieldForOutput2D<T2, nDim2> &tensorFields2, plint boundaryWidth,
    plint levelOfIntegration)
{
    PLB_ASSERT(tensorFields1.getNumLevels() == tensorFields2.getNumLevels() && 
        "MultiLevelTensorFieldForOutput2D must have the save number of levels as the other MultiLevelTensorFieldForOutput2D")

    for (plint iA = 0; iA < tensorFields1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, tensorFields1.getLevel(iA),
            tensorFields2.getLevel(iA), boundaryWidth, levelOfIntegration);
    }
    delete functional;
}

// ====================== TensorFieldBoxProcessingFunctional2D ====================== //
template <typename T, int nDim>
void applyProcessingFunctional(
    TensorFieldBoxProcessingFunctional2D<T, nDim> *functional, const Box2D &domain,
    plint levelOfDomain, std::vector<MultiLevelTensorField2D<T, nDim> *> fields)
{
    plint numLevels = getNumLevels<MultiLevelTensorField2D<T, nDim> >(fields);
    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain,
            extractLevel<MultiTensorField3D<T, nDim>, MultiLevelTensorField2D<T, nDim> >(
                fields, iA));
    }
    delete functional;
}

template <typename T, int nDim>
void integrateProcessingFunctional(
    TensorFieldBoxProcessingFunctional2D<T, nDim> *functional, const Box2D &domain,
    plint levelOfDomain, std::vector<MultiLevelTensorField2D<T, nDim> *> fields,
    plint levelOfIntegration)
{
    plint numLevels = getNumLevels(fields);
    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain,
            extractLevel<MultiTensorField3D<T, nDim>, MultiLevelTensorField2D<T, nDim> >(
                fields, iA),
            levelOfIntegration);
    }
    delete functional;
}

// ====================== TensorFieldBoxProcessingFunctional2D for output ====================== //
template <typename T, int nDim>
void applyProcessingFunctional(
    TensorFieldBoxProcessingFunctional2D<T, nDim> *functional, const Box2D &domain,
    plint levelOfDomain, std::vector<MultiLevelTensorFieldForOutput2D<T, nDim> *> fields)
{
    plint numLevels = getNumLevels<MultiLevelTensorFieldForOutput2D<T, nDim> >(fields);
    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain,
            extractLevel<MultiTensorField3D<T, nDim>, MultiLevelTensorFieldForOutput2D<T, nDim> >(
                fields, iA));
    }
    delete functional;
}

template <typename T, int nDim>
void integrateProcessingFunctional(
    TensorFieldBoxProcessingFunctional2D<T, nDim> *functional, const Box2D &domain,
    plint levelOfDomain, std::vector<MultiLevelTensorFieldForOutput2D<T, nDim> *> fields,
    plint levelOfIntegration)
{
    plint numLevels = getNumLevels(fields);
    for (plint iA = 0; iA < numLevels; ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain,
            extractLevel<MultiTensorField3D<T, nDim>, MultiLevelTensorFieldForOutput2D<T, nDim> >(
                fields, iA),
            levelOfIntegration);
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
Box2D getConsistentDomainThroughLevels(
    const MultiLevelActions2D<T, Descriptor, Engine> &lattices, const Box2D &iniDomain,
    plint levelOfDomain)
{
    if (levelOfDomain == 0)
        return iniDomain;

    plint minLevel = 1;
    for (plint iA = 1; iA <= levelOfDomain; ++iA) {
        if (doesIntersect(lattices.getLevel(iA).getMultiBlockManagement(), iniDomain)) {
            minLevel = iA;
            break;
        }
    }
    return iniDomain.divide(util::intTwoToThePower(levelOfDomain - minLevel));
}
// ====================== BoxProcessingFunctional2D_L ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_L<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelActions2D<T, Descriptor, Engine> &lattices)
{
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(functional->clone(), currentDomain, lattices.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_L<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, plint levelOfIntegration)
{
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_LL ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor3> class Engine, typename V,
    template <typename W> class Descriptor2,
    template <typename V2, template <typename W2> class Descriptor4> class Engine2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LL<T, Descriptor, V, Descriptor2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelActions2D<T, Descriptor, Engine> &lattices1,
    MultiLevelActions2D<V, Descriptor2, Engine2> &lattices2)
{
    PLB_ASSERT(
        lattices1.getNumLevels() == lattices2.getNumLevels()
        && "MultiLevelActions2D must have the save number of levels as the MultiLevelActions2D")

    for (plint iA = 0; iA < lattices1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, lattices1.getLevel(iA), lattices2.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor3> class Engine, typename V,
    template <typename W> class Descriptor2,
    template <typename V2, template <typename W2> class Descriptor4> class Engine2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LL<T, Descriptor, V, Descriptor2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelActions2D<T, Descriptor, Engine> &lattices1,
    MultiLevelActions2D<V, Descriptor2, Engine2> &lattices2, plint levelOfIntegration)
{
    PLB_ASSERT(
        lattices1.getNumLevels() == lattices2.getNumLevels()
        && "MultiLevelActions2D must have the save number of levels as the MultiLevelActions2D")

    for (plint iA = 0; iA < lattices1.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices1.getLevel(iA), lattices2.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_LS ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, MultiLevelScalarField2D<T2> &scalarFields)
{
    PLB_ASSERT(
        lattices.getNumLevels() == scalarFields.getNumLevels()
        && "MultiLevelScalarField2D must have the save number of levels as the "
           "MultiLevelActions2D")
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        applyProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), scalarFields.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, MultiLevelScalarField2D<T2> &scalarFields,
    plint levelOfIntegration)
{
    PLB_ASSERT(
        lattices.getNumLevels() == scalarFields.getNumLevels()
        && "MultiLevelScalarField2D must have the save number of levels as the "
           "MultiLevelActions2D")

    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), scalarFields.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

// ====================== BoxProcessingFunctional2D_LT ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelActions2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T2, nDim> &tensorFields)
{
    PLB_ASSERT(
        lattices.getNumLevels() == tensorFields.getNumLevels()
        && "MultiLevelTensorField2D must have the save number of levels as the "
           "MultiLevelActions2D")
    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

        applyProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), tensorFields.getLevel(iA));
    }
    delete functional;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelActions2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T2, nDim> &tensorFields, plint levelOfIntegration)
{
    PLB_ASSERT(lattices.getNumLevels() == tensorFields.getNumLevels() && 
        "MultiLevelTensorField2D must have the save number of levels as the MultiLevelActions3MultiLevelActions2D")

    for (plint iA = 0; iA < lattices.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
        integrateProcessingFunctional(
            functional->clone(), currentDomain, lattices.getLevel(iA), tensorFields.getLevel(iA),
            levelOfIntegration);
    }
    delete functional;
}

}  // namespace plb

#endif  // MULTI_LEVEL_WRAPPER_2D_HH
