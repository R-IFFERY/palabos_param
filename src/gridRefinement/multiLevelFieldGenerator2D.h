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

#ifndef MULTI_LEVEL_FIELD_GENERATOR_2D_H
#define MULTI_LEVEL_FIELD_GENERATOR_2D_H

#include "core/globalDefs.h"
#include "gridRefinement/couplingInterfaceGenerator2D.h"
#include "gridRefinement/multiLevelNTensorField2D.h"
#include "gridRefinement/multiLevelScalarField2D.h"
#include "gridRefinement/multiLevelTensorField2D.h"
#include "gridRefinement/quadtreeGridStructure.h"

namespace plb {

// ======================================================= //
// =================== Standard MultiLevels ============== //
// ======================================================= //

// ========== MultiLevelScalarField2D ==================== //
template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > generateMultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarField2D<T3> > generateMultiLevelScalarField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices);

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > generateMultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarField2D<T3> > generateMultiLevelScalarField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > generateMultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs, T iniVal);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarField2D<T3> > generateMultiLevelScalarField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, T iniVal);

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > generateMultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain, T iniVal);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarField2D<T3> > generateMultiLevelScalarField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain, T iniVal);

// ========== MultiLevelTensorField2D ==================== //
template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorField2D<T3, nDim> > generateMultiLevelTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorField2D<T3, nDim> > generateMultiLevelTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs, const Array<T, nDim> &iniVal);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorField2D<T3, nDim> > generateMultiLevelTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Array<T, nDim> &iniVal);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain,
    const Array<T, nDim> &iniVal);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorField2D<T3, nDim> > generateMultiLevelTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain, const Array<T, nDim> &iniVal);

// ========== MultiLevelNTensorField2D ==================== //
template <typename T>
std::unique_ptr<MultiLevelNTensorField2D<T> > generateMultiLevelNTensorField2D(
    const QuadtreeGridStructure &qgs);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelNTensorField2D<T3> > generateMultiLevelNTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices);

template <typename T>
std::unique_ptr<MultiLevelNTensorField2D<T> > generateMultiLevelNTensorField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelNTensorField2D<T3> > generateMultiLevelNTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain);

// MultiLevels For Output
// ======================================================= //
// =================== Output MultiLevels ============== //
// ======================================================= //

// ========== MultiLevelScalarFieldForOutput2D ==================== //
template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > generateMultiLevelScalarFieldForOutput2D(
    const QuadtreeGridStructure &qgs, bool crop);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T3> > generateMultiLevelScalarFieldForOutput2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, bool crop);

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > generateMultiLevelScalarFieldForOutput2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain, bool crop);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T3> > generateMultiLevelScalarFieldForOutput2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain, bool crop);

// ========== MultiLevelTensorFieldForOutput2D ==================== //
template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, nDim> >
    generateMultiLevelTensorFieldForOutput2D(const QuadtreeGridStructure &qgs, bool crop);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T3, nDim> >
    generateMultiLevelTensorFieldForOutput2D(
        const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, bool crop);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, nDim> >
    generateMultiLevelTensorFieldForOutput2D(
        const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain, bool crop);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T3, nDim> >
    generateMultiLevelTensorFieldForOutput2D(
        const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
        plint levelOfDomain, bool crop);

// ========== MultiLevelNTensorFieldForOutput2D ==================== //
template <typename T>
std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T> > generateMultiLevelNTensorFieldForOutput2D(
    const QuadtreeGridStructure &qgs, bool crop);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T3> > generateMultiLevelNTensorFieldForOutput2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, bool crop);

template <typename T>
std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T> > generateMultiLevelNTensorFieldForOutput2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain, bool crop);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T3> > generateMultiLevelNTensorFieldForOutput2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain, bool crop);

}  // namespace plb

#endif  // MULTI_LEVEL_FIELD_GENERATOR_2D_H
