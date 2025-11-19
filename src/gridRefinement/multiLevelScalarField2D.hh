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
 * Coupling between grids of different refinement level -- header file.
 */

#ifndef MULTI_LEVEL_SCALAR_FIELD_2D_HH
#define MULTI_LEVEL_SCALAR_FIELD_2D_HH

#include <map>
#include <vector>

#include "core/globalDefs.h"
#include "gridRefinement/boxLogic2D.hh"
#include "gridRefinement/multiLevelScalarField2D.h"
#include "gridRefinement/quadtreeGridStructure.h"

namespace plb {

// ======================================================================= //
// ====================MultiLevelScalarField2D============================ //
// ======================================================================= //

template <typename T>
MultiLevelScalarField2D<T>::MultiLevelScalarField2D(const QuadtreeGridStructure &qgs_) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        gridLevels.push_back(new MultiScalarField2D<T>(
            qgs.getMultiBlockManagement(iLevel, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiScalarAccess<T>()));
    }
}

template <typename T>
MultiLevelScalarField2D<T>::MultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs_, Box2D domain, plint domainLevel) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        Box2D currentDomain = (iLevel - domainLevel >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iLevel - domainLevel))
                                  : domain.divide(util::intTwoToThePower(domainLevel - iLevel));

        gridLevels.push_back(new MultiScalarField2D<T>(
            qgs.getMultiBlockManagement(iLevel, currentDomain, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiScalarAccess<T>()));
    }
}

template <typename T>
MultiLevelScalarField2D<T>::MultiLevelScalarField2D(const QuadtreeGridStructure &qgs_, T iniVal) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        gridLevels.push_back(new MultiScalarField2D<T>(
            qgs.getMultiBlockManagement(iLevel, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiScalarAccess<T>(), iniVal));
    }
}

template <typename T>
MultiLevelScalarField2D<T>::MultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs_, Box2D domain, plint domainLevel, T iniVal) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        Box2D currentDomain = (iLevel - domainLevel >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iLevel - domainLevel))
                                  : domain.divide(util::intTwoToThePower(domainLevel - iLevel));

        gridLevels.push_back(new MultiScalarField2D<T>(
            qgs.getMultiBlockManagement(iLevel, currentDomain, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiScalarAccess<T>(), iniVal));
    }
}

template <typename T>
MultiLevelScalarField2D<T>::MultiLevelScalarField2D(MultiLevelScalarField2D<T> const &rhs) :
    MultiLevel2D(), qgs(rhs.qgs), gridLevels(rhs.gridLevels)
{ }

template <typename T>
MultiLevelScalarField2D<T> &MultiLevelScalarField2D<T>::operator=(
    MultiLevelScalarField2D<T> const &rhs)
{
    MultiLevelScalarField2D<T>(rhs).swap(*this);
    return *this;
}

template <typename T>
void MultiLevelScalarField2D<T>::swap(MultiLevelScalarField2D<T> &rhs)
{
    std::swap(qgs, rhs.qgs);
    std::swap(gridLevels, rhs.gridLevels);
}

template <typename T>
MultiScalarField2D<T> &MultiLevelScalarField2D<T>::getLevel(plint iL)
{
    PLB_ASSERT(iL <= getNumLevels() && iL >= 0)
    return *gridLevels[iL];
}

template <typename T>
MultiScalarField2D<T> const &MultiLevelScalarField2D<T>::getLevel(plint iL) const
{
    PLB_ASSERT(iL <= getNumLevels() && iL >= 0)
    return *gridLevels[iL];
}

template <typename T>
MultiLevelScalarField2D<T>::~MultiLevelScalarField2D()
{
    for (pluint iA = 0; iA < gridLevels.size(); ++iA) {
        delete gridLevels[iA];
    }
}

// ======================================================================= //
// ====================MultiLevelScalarFieldForOutput2D=================== //
// ======================================================================= //

template <typename T>
MultiLevelScalarFieldForOutput2D<T>::MultiLevelScalarFieldForOutput2D(
    const QuadtreeGridStructure &qgs_, bool crop) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        gridLevels.push_back(new MultiScalarField2D<T>(
            qgs.getMultiBlockManagementForOutput(iLevel, crop, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiScalarAccess<T>()));
    }
}

template <typename T>
MultiLevelScalarFieldForOutput2D<T>::MultiLevelScalarFieldForOutput2D(
    const QuadtreeGridStructure &qgs_, Box2D domain, plint domainLevel, bool crop) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        Box2D currentDomain = (iLevel - domainLevel >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iLevel - domainLevel))
                                  : domain.divide(util::intTwoToThePower(domainLevel - iLevel));

        gridLevels.push_back(new MultiScalarField2D<T>(
            qgs.getMultiBlockManagementForOutput(iLevel, currentDomain, crop, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiScalarAccess<T>()));
    }
}

template <typename T>
MultiLevelScalarFieldForOutput2D<T>::MultiLevelScalarFieldForOutput2D(
    MultiLevelScalarFieldForOutput2D<T> const &rhs) :
    MultiLevel2D(), qgs(rhs.qgs), gridLevels(rhs.gridLevels)
{ }

template <typename T>
MultiLevelScalarFieldForOutput2D<T> &MultiLevelScalarFieldForOutput2D<T>::operator=(
    MultiLevelScalarFieldForOutput2D<T> const &rhs)
{
    MultiLevelScalarFieldForOutput2D<T>(rhs).swap(*this);
    return *this;
}

template <typename T>
void MultiLevelScalarFieldForOutput2D<T>::swap(MultiLevelScalarFieldForOutput2D<T> &rhs)
{
    std::swap(qgs, rhs.qgs);
    std::swap(gridLevels, rhs.gridLevels);
}

template <typename T>
MultiLevelScalarFieldForOutput2D<T>::~MultiLevelScalarFieldForOutput2D()
{
    for (pluint iA = 0; iA < gridLevels.size(); ++iA) {
        delete gridLevels[iA];
    }
}

}  // namespace plb

#endif  // MULTI_LEVEL_SCALAR_FIELD_2D_HH
