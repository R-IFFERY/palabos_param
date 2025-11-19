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

#ifndef MULTI_LEVEL_WRAPPER_2D_H
#define MULTI_LEVEL_WRAPPER_2D_H

#include <map>
#include <vector>

#include "core/globalDefs.h"
#include "gridRefinement/couplingInterfaceGenerator2D.h"
#include "gridRefinement/multiLevelNTensorField2D.h"
#include "gridRefinement/multiLevelScalarField2D.h"
#include "gridRefinement/multiLevelTensorField2D.h"
#include "gridRefinement/couplingActionsGenerator2D.h"
namespace plb {

// ======================================================================= //
// ==================== MULTI LEVEL LATTICE WRAPPERS ===================== //
// ======================================================================= //

// ====================== BoxProcessingFunctional2D ====================== //
inline void applyProcessingFunctional(
    BoxProcessingFunctional2D *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevel2D *> &levels, plint numLevels);

inline void integrateProcessingFunctional(
    BoxProcessingFunctional2D *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevel2D *> &levels, plint numLevels, plint levelOfIntegration = 0);

inline void integrateProcessingFunctional(
    BoxProcessingFunctional2D *functional, Box2D domain, plint levelOfDomain, MultiLevel2D &actor,
    std::vector<MultiLevel2D *> multiBlockArgs, plint numLevels, plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_L ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_L<T, Descriptor> *, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_L<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_LL ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor3> class Engine, typename V,
    template <typename W> class Descriptor2,
    template <typename V2, template <typename W2> class Descriptor4> class Engine2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LL<T, Descriptor, V, Descriptor2> *, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices1,
    MultiLevelCoupling2D<V, Descriptor2, Engine2> &lattices2);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor3> class Engine, typename V,
    template <typename W> class Descriptor2,
    template <typename V2, template <typename W2> class Descriptor4> class Engine2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LL<T, Descriptor, V, Descriptor2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices1,
    MultiLevelCoupling2D<V, Descriptor2, Engine2> &lattices2, plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_LS ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarField2D<T2> &scalarFields);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarField2D<T2> &scalarFields, plint levelOfIntegration = 0);

// ==================== BoxProcessingFunctional2D_LS For Output ============ //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarFieldForOutput2D<T2> &scalarFields);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarFieldForOutput2D<T2> &scalarFields, plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_LT ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T2, nDim> &tensorFields);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T2, nDim> &tensorFields, plint levelOfIntegration = 0);

// ================= BoxProcessingFunctional2D_LT for output================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensorFields);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensorFields, plint levelOfIntegration = 0);

// ====================== ScalarFieldBoxProcessingFunctional2D ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void applyProcessingFunctional(
    LatticeBoxProcessingFunctional2D<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelCoupling2D<T, Descriptor, Engine> *> fields);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void integrateProcessingFunctional(
    LatticeBoxProcessingFunctional2D<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelCoupling2D<T, Descriptor, Engine> *> fields,
    plint levelOfIntegration = 0);

// ======================================================================= //
// ======================== SCALAR FIELD WRAPPERS ======================== //
// ======================================================================= //

template <typename T>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_S<T> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T> &scalarField);

template <typename T>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_S<T> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T> &scalarField, plint levelOfIntegration);

// ====================== ForOutput ====================== //

template <typename T>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_S<T> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T> &scalarField);

template <typename T>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_S<T> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T> &scalarField, plint levelOfIntegration);

// ====================== BoxProcessingFunctional2D_SS ====================== //
template <typename T1, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_SS<T1, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T1> &scalarField1, MultiLevelScalarField2D<T2> &scalarField);

template <typename T1, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_SS<T1, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T1> &scalarField1, MultiLevelScalarField2D<T2> &scalarField2,
    plint levelOfIntegration = 0);

// ================= BoxProcessingFunctional2D_SS ForOutput ================= //
template <typename T1, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_SS<T1, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T1> &scalarField1,
    MultiLevelScalarFieldForOutput2D<T2> &scalarField);

template <typename T1, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_SS<T1, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T1> &scalarField1,
    MultiLevelScalarFieldForOutput2D<T2> &scalarField2, plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_ST ====================== //
template <typename T1, typename T2, int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T1> &scalar, MultiLevelTensorField2D<T2, nDim> &tensor);

template <typename T1, typename T2, int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarField2D<T1> &scalar, MultiLevelTensorField2D<T2, nDim> &tensor,
    plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_ST for Output====================== //
template <typename T1, typename T2, int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T1> &scalar,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensor);

template <typename T1, typename T2, int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelScalarFieldForOutput2D<T1> &scalar,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensor, plint levelOfIntegration = 0);

// ====================== BoundedBoxProcessingFunctional2D_ST ====================== //
template <typename T1, typename T2, int nDim>
void applyProcessingFunctional(
    BoundedBoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelScalarField2D<T1> &scalar,
    MultiLevelTensorField2D<T2, nDim> &tensor, plint boundaryWidth);

template <typename T1, typename T2, int nDim>
void integrateProcessingFunctional(
    BoundedBoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelScalarField2D<T1> &scalar,
    MultiLevelTensorField2D<T2, nDim> &tensor, plint boundaryWidth, plint levelOfIntegration = 0);

// ====================== BoundedBoxProcessingFunctional2D_ST for Output====================== //
template <typename T1, typename T2, int nDim>
void applyProcessingFunctional(
    BoundedBoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelScalarFieldForOutput2D<T1> &scalar,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensor, plint boundaryWidth);

template <typename T1, typename T2, int nDim>
void integrateProcessingFunctional(
    BoundedBoxProcessingFunctional2D_ST<T1, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelScalarFieldForOutput2D<T1> &scalar,
    MultiLevelTensorFieldForOutput2D<T2, nDim> &tensor, plint boundaryWidth,
    plint levelOfIntegration = 0);

// ====================== ScalarFieldBoxProcessingFunctional2D ====================== //
template <typename T>
void applyProcessingFunctional(
    ScalarFieldBoxProcessingFunctional2D<T> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelScalarField2D<T> *> fields);

template <typename T>
void integrateProcessingFunctional(
    ScalarFieldBoxProcessingFunctional2D<T> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelScalarField2D<T> *> fields, plint levelOfIntegration = 0);

// ====================== ScalarFieldBoxProcessingFunctional2D For Output ====================== //
template <typename T>
void applyProcessingFunctional(
    ScalarFieldBoxProcessingFunctional2D<T> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelScalarFieldForOutput2D<T> *> fields);

template <typename T>
void integrateProcessingFunctional(
    ScalarFieldBoxProcessingFunctional2D<T> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelScalarFieldForOutput2D<T> *> fields, plint levelOfIntegration = 0);

// ======================================================================= //
// ======================== TENSOR FIELD WRAPPERS ======================== //
// ======================================================================= //

// ====================== BoxProcessingFunctional2D_TT ====================== //
template <typename T1, int nDim1, typename T2, int nDim2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorField2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorField2D<T2, nDim2> &tensorFields);

template <typename T1, int nDim1, typename T2, int nDim2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorField2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorField2D<T2, nDim2> &tensorFields2, plint levelOfIntegration = 0);

// ============== BoxProcessingFunctional2D_TT For Output ================ //
template <typename T1, int nDim1, typename T2, int nDim2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorFieldForOutput2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorFieldForOutput2D<T2, nDim2> &tensorFields);

template <typename T1, int nDim1, typename T2, int nDim2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorFieldForOutput2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorFieldForOutput2D<T2, nDim2> &tensorFields2, plint levelOfIntegration = 0);

// ====================== BoundedBoxProcessingFunctional2D_TT ====================== //
template <typename T1, int nDim1, typename T2, int nDim2>
void applyProcessingFunctional(
    BoundedBoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorField2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorField2D<T2, nDim2> &tensorFields, plint boundaryWidth);

template <typename T1, int nDim1, typename T2, int nDim2>
void integrateProcessingFunctional(
    BoundedBoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorField2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorField2D<T2, nDim2> &tensorFields2, plint boundaryWidth,
    plint levelOfIntegration = 0);

// =============== BoundedBoxProcessingFunctional2D_TT For Output ================ //
template <typename T1, int nDim1, typename T2, int nDim2>
void applyProcessingFunctional(
    BoundedBoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorFieldForOutput2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorFieldForOutput2D<T2, nDim2> &tensorFields, plint boundaryWidth);

template <typename T1, int nDim1, typename T2, int nDim2>
void integrateProcessingFunctional(
    BoundedBoxProcessingFunctional2D_TT<T1, nDim1, T2, nDim2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelTensorFieldForOutput2D<T1, nDim1> &tensorFields1,
    MultiLevelTensorFieldForOutput2D<T2, nDim2> &tensorFields2, plint boundaryWidth,
    plint levelOfIntegration = 0);

// ====================== TensorFieldBoxProcessingFunctional2D ====================== //
template <typename T, int nDim>
void applyProcessingFunctional(
    TensorFieldBoxProcessingFunctional2D<T, nDim> *functional, const Box2D &domain,
    plint levelOfDomain, std::vector<MultiLevelTensorField2D<T, nDim> *> fields);

template <typename T, int nDim>
void integrateProcessingFunctional(
    TensorFieldBoxProcessingFunctional2D<T, nDim> *functional, const Box2D &domain,
    plint levelOfDomain, std::vector<MultiLevelTensorField2D<T, nDim> *> fields,
    plint levelOfIntegration = 0);

// =============== TensorFieldBoxProcessingFunctional2D For Output ================ //
template <typename T, int nDim>
void applyProcessingFunctional(
    TensorFieldBoxProcessingFunctional2D<T, nDim> *functional, const Box2D &domain,
    plint levelOfDomain, std::vector<MultiLevelTensorFieldForOutput2D<T, nDim> *> fields);

template <typename T, int nDim>
void integrateProcessingFunctional(
    TensorFieldBoxProcessingFunctional2D<T, nDim> *functional, const Box2D &domain,
    plint levelOfDomain, std::vector<MultiLevelTensorFieldForOutput2D<T, nDim> *> fields,
    plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_L ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_L<T, Descriptor> *, Box2D domain, plint levelOfDomain,
    MultiLevelActions2D<T, Descriptor, Engine> &lattices);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_L<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_LL ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor3> class Engine, typename V,
    template <typename W> class Descriptor2,
    template <typename V2, template <typename W2> class Descriptor4> class Engine2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LL<T, Descriptor, V, Descriptor2> *, Box2D domain,
    plint levelOfDomain, MultiLevelActions2D<T, Descriptor, Engine> &lattices1,
    MultiLevelActions2D<V, Descriptor2, Engine2> &lattices2);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor3> class Engine, typename V,
    template <typename W> class Descriptor2,
    template <typename V2, template <typename W2> class Descriptor4> class Engine2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LL<T, Descriptor, V, Descriptor2> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelActions2D<T, Descriptor, Engine> &lattices1,
    MultiLevelActions2D<V, Descriptor2, Engine2> &lattices2, plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_LS ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelActions2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarField2D<T2> &scalarFields);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LS<T, Descriptor, T2> *functional, Box2D domain, plint levelOfDomain,
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, MultiLevelScalarField2D<T2> &scalarFields,
    plint levelOfIntegration = 0);

// ====================== BoxProcessingFunctional2D_LT ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void applyProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelActions2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T2, nDim> &tensorFields);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T2,
    int nDim>
void integrateProcessingFunctional(
    BoxProcessingFunctional2D_LT<T, Descriptor, T2, nDim> *functional, Box2D domain,
    plint levelOfDomain, MultiLevelActions2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T2, nDim> &tensorFields, plint levelOfIntegration = 0);

// ====================== ScalarFieldBoxProcessingFunctional2D ====================== //
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void applyProcessingFunctional(
    LatticeBoxProcessingFunctional2D<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelActions2D<T, Descriptor, Engine> *> fields);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void integrateProcessingFunctional(
    LatticeBoxProcessingFunctional2D<T, Descriptor> *functional, Box2D domain, plint levelOfDomain,
    std::vector<MultiLevelActions2D<T, Descriptor, Engine> *> fields, plint levelOfIntegration = 0);

}  // namespace plb

#endif  // MULTI_LEVEL_WRAPPER_2D_H
