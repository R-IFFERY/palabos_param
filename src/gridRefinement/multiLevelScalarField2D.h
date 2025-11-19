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

#ifndef MULTI_LEVEL_SCALAR_FIELD_2D_H
#define MULTI_LEVEL_SCALAR_FIELD_2D_H

#include <map>
#include <vector>

#include "core/globalDefs.h"
#include "gridRefinement/boxLogic2D.h"
#include "gridRefinement/multiLevel2D.h"
#include "gridRefinement/quadtreeGridStructure.h"

namespace plb {

template <typename T>
class MultiLevelScalarField2D : public MultiLevel2D {
public:
    // The dynamics dyn must be right for the coarsest instantiated level.
    MultiLevelScalarField2D(const QuadtreeGridStructure &qgs_);
    MultiLevelScalarField2D(const QuadtreeGridStructure &qgs_, Box2D domain, plint domainLevel);
    MultiLevelScalarField2D(const QuadtreeGridStructure &qgs_, T iniVal);
    MultiLevelScalarField2D(
        const QuadtreeGridStructure &qgs_, Box2D domain, plint domainLevel, T iniVal);

    MultiLevelScalarField2D(MultiLevelScalarField2D<T> const &rhs);
    MultiLevelScalarField2D<T> &operator=(MultiLevelScalarField2D<T> const &rhs);
    void swap(MultiLevelScalarField2D<T> &rhs);
    ~MultiLevelScalarField2D();

    virtual MultiScalarField2D<T> const &getLevel(plint iL) const;
    virtual MultiScalarField2D<T> &getLevel(plint iL);

    plint getNumLevels() const
    {
        return qgs.getNumLevels();
    }

    QuadtreeGridStructure const &getQgs() const
    {
        return qgs;
    }

private:
    QuadtreeGridStructure qgs;

private:
    std::vector<MultiScalarField2D<T> *> gridLevels;
};

template <typename T>
class MultiLevelScalarFieldForOutput2D : public MultiLevel2D {
public:
    // The dynamics dyn must be right for the coarsest instantiated level.
    MultiLevelScalarFieldForOutput2D(const QuadtreeGridStructure &qgs_, bool crop);
    MultiLevelScalarFieldForOutput2D(
        const QuadtreeGridStructure &qgs_, Box2D domain, plint domainLevel, bool crop);
    MultiLevelScalarFieldForOutput2D(MultiLevelScalarFieldForOutput2D<T> const &rhs);
    MultiLevelScalarFieldForOutput2D<T> &operator=(MultiLevelScalarFieldForOutput2D<T> const &rhs);
    void swap(MultiLevelScalarFieldForOutput2D<T> &rhs);
    ~MultiLevelScalarFieldForOutput2D();

    virtual MultiScalarField2D<T> const &getLevel(plint iL) const
    {
        PLB_ASSERT(iL <= getNumLevels() && iL >= 0)
        return *gridLevels[iL];
    }

    virtual MultiScalarField2D<T> &getLevel(plint iL)
    {
        PLB_ASSERT(iL <= getNumLevels() && iL >= 0)
        return *gridLevels[iL];
    }

    plint getNumLevels() const
    {
        return qgs.getNumLevels();
    }

    QuadtreeGridStructure const &getQgs() const
    {
        return qgs;
    }

private:
    QuadtreeGridStructure qgs;

private:
    std::vector<MultiScalarField2D<T> *> gridLevels;
};

}  // namespace plb

#endif  // MULTI_LEVEL_SCALAR_FIELD_2D_H
