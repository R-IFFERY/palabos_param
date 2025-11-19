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

#ifndef MULTI_LEVEL_TENSOR_FIELD_2D_HH
#define MULTI_LEVEL_TENSOR_FIELD_2D_HH

#include <map>
#include <vector>

#include "core/globalDefs.h"
#include "gridRefinement/boxLogic2D.hh"
#include "gridRefinement/multiLevelTensorField2D.h"
#include "gridRefinement/quadtreeGridStructure.h"

namespace plb {

// ======================================================================= //
// ====================MultiLevelTensorField2D============================ //
// ======================================================================= //

template <typename T, int nDim>
MultiLevelTensorField2D<T, nDim>::MultiLevelTensorField2D(const QuadtreeGridStructure &qgs_) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        gridLevels.push_back(new MultiTensorField2D<T, nDim>(
            qgs.getMultiBlockManagement(iLevel, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiTensorAccess<T, nDim>()));
    }
}

template <typename T, int nDim>
MultiLevelTensorField2D<T, nDim>::MultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs_, Box2D domain, plint domainLevel) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        Box2D currentDomain = (iLevel - domainLevel >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iLevel - domainLevel))
                                  : domain.divide(util::intTwoToThePower(domainLevel - iLevel));

        gridLevels.push_back(new MultiTensorField2D<T, nDim>(
            qgs.getMultiBlockManagement(iLevel, currentDomain, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiTensorAccess<T, nDim>()));
    }
}

template <typename T, int nDim>
MultiLevelTensorField2D<T, nDim>::MultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs_, const Array<T, nDim> &iniVal) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        gridLevels.push_back(new MultiTensorField2D<T, nDim>(
            qgs.getMultiBlockManagement(iLevel, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiTensorAccess<T, nDim>(), iniVal));
    }
}

template <typename T, int nDim>
MultiLevelTensorField2D<T, nDim>::MultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs_, Box2D domain, plint domainLevel,
    const Array<T, nDim> &iniVal) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        Box2D currentDomain = (iLevel - domainLevel >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iLevel - domainLevel))
                                  : domain.divide(util::intTwoToThePower(domainLevel - iLevel));

        gridLevels.push_back(new MultiTensorField2D<T, nDim>(
            qgs.getMultiBlockManagement(iLevel, currentDomain, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiTensorAccess<T, nDim>(), iniVal));
    }
}

template <typename T, int nDim>
MultiLevelTensorField2D<T, nDim>::MultiLevelTensorField2D(
    MultiLevelTensorField2D<T, nDim> const &rhs) :
    MultiLevel2D(), qgs(rhs.qgs), gridLevels(rhs.gridLevels)
{ }

template <typename T, int nDim>
MultiLevelTensorField2D<T, nDim> &MultiLevelTensorField2D<T, nDim>::operator=(
    MultiLevelTensorField2D<T, nDim> const &rhs)
{
    MultiLevelTensorField2D<T, nDim>(rhs).swap(*this);
    return *this;
}

template <typename T, int nDim>
void MultiLevelTensorField2D<T, nDim>::swap(MultiLevelTensorField2D<T, nDim> &rhs)
{
    std::swap(qgs, rhs.qgs);
    std::swap(gridLevels, rhs.gridLevels);
}

template <typename T, int nDim>
MultiLevelTensorField2D<T, nDim>::~MultiLevelTensorField2D()
{
    for (pluint iA = 0; iA < gridLevels.size(); ++iA) {
        delete gridLevels[iA];
    }
}

// ======================================================================= //
// ====================MultiLevelTensorFieldForOutput2D=================== //
// ======================================================================= //

template <typename T, int nDim>
MultiLevelTensorFieldForOutput2D<T, nDim>::MultiLevelTensorFieldForOutput2D(
    const QuadtreeGridStructure &qgs_, bool crop) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        gridLevels.push_back(new MultiTensorField2D<T, nDim>(
            qgs.getMultiBlockManagementForOutput(iLevel, crop, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiTensorAccess<T, nDim>()));
    }
}

template <typename T, int nDim>
MultiLevelTensorFieldForOutput2D<T, nDim>::MultiLevelTensorFieldForOutput2D(
    const QuadtreeGridStructure &qgs_, Box2D domain, plint domainLevel, bool crop) :
    MultiLevel2D(), qgs(qgs_)
{
    for (plint iLevel = 0; iLevel < getNumLevels(); ++iLevel) {
        Box2D currentDomain = (iLevel - domainLevel >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iLevel - domainLevel))
                                  : domain.divide(util::intTwoToThePower(domainLevel - iLevel));

        gridLevels.push_back(new MultiTensorField2D<T, nDim>(
            qgs.getMultiBlockManagementForOutput(iLevel, currentDomain, crop, 1),
            defaultMultiBlockPolicy2D().getBlockCommunicator(),
            defaultMultiBlockPolicy2D().getCombinedStatistics(),
            defaultMultiBlockPolicy2D().getMultiTensorAccess<T, nDim>()));
    }
}

template <typename T, int nDim>
MultiLevelTensorFieldForOutput2D<T, nDim>::MultiLevelTensorFieldForOutput2D(
    MultiLevelTensorFieldForOutput2D<T, nDim> const &rhs) :
    MultiLevel2D(), qgs(rhs.qgs), gridLevels(rhs.gridLevels)
{ }

template <typename T, int nDim>
MultiLevelTensorFieldForOutput2D<T, nDim> &MultiLevelTensorFieldForOutput2D<T, nDim>::operator=(
    MultiLevelTensorFieldForOutput2D<T, nDim> const &rhs)
{
    MultiLevelTensorFieldForOutput2D<T, nDim>(rhs).swap(*this);
    return *this;
}

template <typename T, int nDim>
void MultiLevelTensorFieldForOutput2D<T, nDim>::swap(MultiLevelTensorFieldForOutput2D<T, nDim> &rhs)
{
    std::swap(qgs, rhs.qgs);
    std::swap(gridLevels, rhs.gridLevels);
}

template <typename T, int nDim>
MultiLevelTensorFieldForOutput2D<T, nDim>::~MultiLevelTensorFieldForOutput2D()
{
    for (pluint iA = 0; iA < gridLevels.size(); ++iA) {
        delete gridLevels[iA];
    }
}

}  // namespace plb

#endif  // MULTI_LEVEL_TENSOR_FIELD_2D_HH
