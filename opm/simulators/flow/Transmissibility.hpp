// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 *
 * \copydoc Opm::Transmissibility
 */
#ifndef OPM_TRANSMISSIBILITY_HPP
#define OPM_TRANSMISSIBILITY_HPP

#include <dune/common/fvector.hh>
#include <dune/common/fmatrix.hh>

#include <opm/grid/common/CartesianIndexMapper.hpp>
#include <opm/grid/LookUpData.hh>


#include <array>
#include <functional>
#include <map>
#include <optional>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace Opm {

class KeywordLocation;
class EclipseState;
struct NNCdata;
class TransMult;


template<class Grid, class GridView, class ElementMapper, class CartesianIndexMapper, class Scalar>
class Transmissibility {
    // Grid and world dimension
    enum { dimWorld = GridView::dimensionworld };
public:

    using DimMatrix = Dune::FieldMatrix<Scalar, dimWorld, dimWorld>;
    using DimVector = Dune::FieldVector<Scalar, dimWorld>;

    Transmissibility(const EclipseState& eclState,
                     const GridView& gridView,
                     const CartesianIndexMapper& cartMapper,
                     const Grid& grid,
                     std::function<std::array<double,dimWorld>(int)> centroids,
                     bool enableEnergy,
                     bool enableDiffusivity,
                     bool enableDispersivity);

    /*!
     * \brief Return the permeability for an element.
     */
    const DimMatrix& permeability(unsigned elemIdx) const
    { return permeability_[elemIdx]; }

    /*!
     * \brief Return the transmissibility for the intersection between two elements.
     */
    Scalar transmissibility(unsigned elemIdx1, unsigned elemIdx2) const;

    //! \brief The transmissibility between two elements, if the grid joins them.
    std::optional<Scalar> findTransmissibility(unsigned elemIdx1, unsigned elemIdx2) const;

    /*!
     * \brief The twin of each element in the other continuum of a dual-porosity
     *        run, for the gravity drainage: its element index, or -1 if the
     *        element has no matrix-fracture coupling on this process.
     *
     * Empty unless the run selects a gravity drainage model.
     */
    const std::vector<int>& dualPorosityTwins() const
    { return dualPorosityTwins_; }

    /*!
     * \brief Set the transmissibility of a connection which is not a geometric face.
     *
     * This is for connections authored by something other than the grid -- an auxiliary
     * cell's connection list, for instance -- where the transmissibility is computed by
     * the author rather than from face geometry.  It may be called again to update the
     * value of an existing connection, which is how a connection whose transmissibility
     * depends on the solution (a fracture aperture, say) is refreshed between
     * iterations without touching the sparsity pattern.
     */
    void setTransmissibility(unsigned elemIdx1, unsigned elemIdx2, Scalar value);

    /*!
     * \brief Set the thermal half transmissibility of a non-geometric connection.
     *
     * Directional: call it once for each ordering of the two degrees of freedom.
     */
    void setThermalHalfTrans(unsigned insideElemIdx, unsigned outsideElemIdx, Scalar value);

    /*!
     * \brief Return the transmissibility for a given boundary segment.
     */
    Scalar transmissibilityBoundary(unsigned elemIdx, unsigned boundaryFaceIdx) const;

    /*!
     * \brief Return the thermal "half transmissibility" for the intersection between two
     *        elements.
     *
     * The "half transmissibility" features all sub-expressions of the "thermal
     * transmissibility" which can be precomputed, i.e. they are not dependent on the
     * current solution:
     *
     * H_t = A * (n*d)/(d*d);
     *
     * where A is the area of the intersection between the inside and outside elements, n
     * is the outer unit normal, and d is the distance between the center of the inside
     * cell and the center of the intersection.
     */
    Scalar thermalHalfTrans(unsigned insideElemIdx, unsigned outsideElemIdx) const;

    /*!
     * \brief One-sided (half) transmissibility of the face between two
     *        cells, seen from the inside cell (NTG applied, before face
     *        multipliers). Only available when setStoreHalfTrans(true)
     *        was called before update(); used by the adjoint module for
     *        the permeability chain rule
     *        dT/dK_inside = (h_out/(h_in+h_out))^2 dh_in/dK_inside.
     */
    Scalar halfTransmissibility(unsigned insideElemIdx, unsigned outsideElemIdx) const;

    //! \brief Enable storage of the one-sided half transmissibilities
    //!        (call before update()).
    void setStoreHalfTrans(bool yesno)
    { storeHalfTrans_ = yesno; }

    bool storeHalfTrans() const
    { return storeHalfTrans_; }

    Scalar thermalHalfTransBoundary(unsigned insideElemIdx, unsigned boundaryFaceIdx) const;

    const std::map<std::pair<unsigned, unsigned>, Scalar>& getThermalHalfTransBoundary() const;

    /*!
     * \brief Return the diffusivity for the intersection between two elements.
     */
    Scalar diffusivity(unsigned elemIdx1, unsigned elemIdx2) const;

    /*!
     * \brief Return the dispersivity for the intersection between two elements.
     */
    Scalar dispersivity(unsigned elemIdx1, unsigned elemIdx2) const;

    /*!
     * \brief Actually compute the transmissibility over a face as a pre-compute step.
     *
     * This code actually uses the direction specific "centroids" of
     * each element. These "centroids" are _not_ the identical
     * barycenter of the element, but the middle of the centers of the
     * faces of the logical Cartesian cells, i.e., the centers of the
     * faces of the reference elements. We do things this way because
     * the barycenter of the element can be located outside of the
     * element for sufficiently "ugly" (i.e., thin and "non-flat")
     * elements which in turn leads to quite wrong
     * permeabilities. This approach is probably not always correct
     * either but at least it seems to be much better.
     */
    void finishInit(const std::function<unsigned int(unsigned int)>& map = {})
    {
        this->update(true, TransUpdateQuantities::All, map, /*applyNncMultRegT = */ true);
    }

    /*!
     * \brief Compute all transmissibilities
     *
     * \param[in] global Whether or not to call \c update() on all
     *   processes.  Also, this updates the "thermal half
     *   transmissibilities" if energy is enabled.
     *
     * \param[in] trans Indicating whether we only allocate and upate trans_ without considering
     *   thermalHalfTrans_, diffusivity_, dispersivity_. For many usage, we only need trans_,
     *   e.g. weights for domain decomposition, INIT file output. It might change following
     *   further development.
     *     Trans  only update the trans_, which is related to permeability
     *     All    upate rans_, thermalHalfTrans_, diffusivity_ and dispersivity_.
     *
     * \param[in] map Undocumented.
     *
     * \param[in] applyNncMultRegT Whether or not to apply regional
     *   multipliers to explicit NNCs.  Explicit NNCs are those entered
     *   directly in the input data, e.g., through the NNC/EDITNNC/EDITNNCR
     *   keywords, or the result of generating connections to or within
     *   numerical aquifers.  Default value: \c false, meaning do not apply
     *   regional multipliers to explicit NNCs.
     */
    enum class TransUpdateQuantities { Trans, All };
    void update(bool global, TransUpdateQuantities update_quantities = TransUpdateQuantities::All,
                const std::function<unsigned int(unsigned int)>& map = {}, bool applyNncMultRegT = false);

    /// Connections of refined cells' hosts as the unrefined grid has them, keyed
    /// by the two level-zero Cartesian indices, smaller first.  For output.
    const std::map<std::pair<int,int>, Scalar>& hostLevelTransmissibilities() const
    { return hostLevelTrans_; }

protected:
    void updateFromEclState_(bool global);

    void removeNonCartesianTransmissibilities_(bool removeAll);

    struct FaceInfo
    {
        DimVector faceCenter;
        int faceIdx;
        unsigned elemIdx;
        unsigned cartElemIdx;
    };

    /// \brief Apply the Multipliers for the case PINCH(4)==TOPBOT
    ///
    /// \param trans Resulting transmissibility
    /// \param inside Info describing inside face
    /// \param outside Info describing outside face
    /// \param transMult Transmissibility multiplier info
    /// \param cartDims Cartesian dimensions of grid
    void applyAllZMultipliers_(Scalar& trans,
                               const FaceInfo& inside,
                               const FaceInfo& outside,
                               const TransMult& transMult,
                               const std::array<int, dimWorld>& cartDims);

    /// \brief Creates TRANS{XYZ} arrays for modification by FieldProps data
    ///
    /// \param is_tran Whether TRAN{XYZ} will be modified. If entry is false the array will be empty
    /// \returns an array of vector (TRANX, TRANY, TRANZ}
    std::array<std::vector<double>,3>
    createTransmissibilityArrays_(const std::array<bool,3>& is_tran);

    /// \brief overwrites calculated transmissibilities
    ///
    /// \param is_tran Whether TRAN{XYZ} have been modified.
    /// \param trans Arrays with modified transmissibilities TRAN{XYZ}
    void resetTransmissibilityFromArrays_(const std::array<bool,3>& is_tran,
                                          const std::array<std::vector<double>,3>& trans);

    template <class Intersection>
    void computeFaceProperties(const Intersection& intersection,
                               FaceInfo& inside,
                               FaceInfo& outside,
                               DimVector& faceAreaNormal,
                               /*isCpGrid=*/std::false_type) const;

    template <class Intersection>
    void computeFaceProperties(const Intersection& intersection,
                               FaceInfo& inside,
                               FaceInfo& outside,
                               DimVector& faceAreaNormal,
                               /*isCpGrid=*/std::true_type) const;

    /*
     * \brief Applies additional transmissibilities specified via NNC keyword.
     *
     * Applies only those NNC that are actually represented by the grid. These may
     * NNCs due to faults or NNCs that are actually neighbours. In both cases that
     * specified transmissibilities (scaled by EDITNNC) will be added to the already
     * existing models.
     *
     * \param cartesianToCompressed Vector containing the compressed index (or -1 for inactive
     *                              cells) as the element at the cartesian index.
     * \return Nothing.
     */
    //! \brief Children of each deck cell, for connections stated in deck indices.
    //!
    //! Without refinement each deck cell is one leaf cell. With it, a connection
    //! stated between deck cells became a connection between each pair of the two
    //! cells' children that the grid joined, so every one of them is needed.
    using CartesianToLeaf = std::unordered_map<std::size_t,std::vector<int>>;

    /// \param reportDroppedTwins True to report the matrix-fracture couplings dropped for an inactive
    ///                           twin; collective, as the count is summed over the processes.
    void applyNncToGridTrans_(const CartesianToLeaf& cartesianToCompressed,
                              bool reportDroppedTwins);

    /// Zero-based IJK of a level-zero Cartesian index, for diagnostics.
    std::array<int,3> ijkFromCartesian_(std::size_t cartIdx) const;

    //! \brief The level-zero hosts' own transmissibilities, for the output's
    //!        global section and the deck's TRAN* edits.
    void computeHostLevelTrans_();

    // LGR rules that differ from upstream's apply to the Conforming backend only.
    bool conformingLgr_() const;

    //! \brief Render one deck cell as (i,j,k).
    std::string ijkString_(std::size_t cartIdx) const;

    //! \brief Render a sample of dropped connections as deck (i,j,k) pairs.
    std::string describeDroppedNnc_(const std::vector<std::pair<std::size_t,std::size_t>>& sample,
                                    std::size_t total) const;


    /// \brief Applies the previous calculate transmissibilities to the NNCs created via PINCH
    ///
    /// \param cartesianToCompressed Vector containing the compressed index (or -1 for inactive
    ///                              cells) as the element at the cartesian index.
    /// \param applyNncMultregT      True to apply NNC to region transmissibility multipliers
    void applyPinchNncToGridTrans_(const CartesianToLeaf& cartesianToCompressed,
                                   bool applyNncMultregT);

    /// \brief Multiplies the grid transmissibilities according to EDITNNC.
    void applyEditNncToGridTrans_(const CartesianToLeaf& globalToLocal);

    /// \brief Resets the grid transmissibilities according to EDITNNCR.
    void applyEditNncrToGridTrans_(const CartesianToLeaf& globalToLocal);

    void applyNncMultreg_(const CartesianToLeaf& globalToLocal);

    void applyEditNncToGridTransHelper_(const CartesianToLeaf& globalToLocal,
                                        const std::string& keyword, const std::vector<NNCdata>& nncs,
                                        const std::function<KeywordLocation(const NNCdata&)>& getLocation,
                                        const std::function<void(Scalar&, const Scalar&)>& apply);

    void extractPermeability_();

    void extractPermeability_(const std::function<unsigned int(unsigned int)>& map);

    void applyDualPorosityPermScaling_(const std::function<unsigned int(unsigned int)>& map);

    void extractPorosity_();

    void extractDispersion_();

    static Scalar computeHalfTrans_(const DimVector& areaNormal,
                                    int faceIdx, // in the reference element that contains the intersection
                                    const DimVector& distance,
                                    const DimMatrix& perm);

    static Scalar computeHalfDiffusivity_(const DimVector& areaNormal,
                                          const DimVector& distance,
                                          const Scalar poro);

    DimVector distanceVector_(const DimVector& faceCenter,
                              const unsigned& cellIdx) const;

    void applyMultipliers_(Scalar& trans,
                           unsigned faceIdx,
                           unsigned cartElemIdx,
                           const TransMult& transMult) const;

    static void applyNtg_(Scalar& trans,
                          const FaceInfo& face,
                          const std::vector<double>& ntg);

    /// Look a connection up, reporting which one is missing rather than
    /// leaving std::unordered_map::at to say only "key not found".
    Scalar lookupTrans_(const std::unordered_map<std::uint64_t, Scalar>& map,
                        unsigned elemIdx1, unsigned elemIdx2,
                        std::string_view what) const;

    /// Cell index, its Cartesian index, and on a refined grid its level.
    std::string describeCell_(unsigned elemIdx) const;

    /// Whether the grid has an intersection between the two cells.
    bool gridJoins_(unsigned elemIdx1, unsigned elemIdx2) const;

    std::vector<DimMatrix> permeability_;
    // dual porosity: the factor the permeability of each element was scaled with (the fracture
    // porosity), empty when the scaling is not active
    std::vector<Scalar> fracturePermeabilityScale_;
    std::vector<Scalar> porosity_;
    std::vector<Scalar> dispersion_;
    std::unordered_map<std::uint64_t, Scalar> trans_;
    //! The twin element of each element, -1 if none, for the dual-porosity
    //! gravity drainage.
    std::vector<int> dualPorosityTwins_;
    const EclipseState& eclState_;
    const GridView& gridView_;
    const CartesianIndexMapper& cartMapper_;
    const Grid& grid_;
    std::function<std::array<double,dimWorld>(int)> centroids_;
    std::vector<std::array<double,dimWorld>> centroids_cache_;
    Scalar transmissibilityThreshold_;
    std::map<std::pair<unsigned, unsigned>, Scalar> transBoundary_;
    std::map<std::pair<unsigned, unsigned>, Scalar> thermalHalfTransBoundary_;
    bool enableEnergy_;
    bool enableDiffusivity_;
    bool enableDispersivity_;
    std::map<std::pair<int,int>, Scalar> hostLevelTrans_;
    bool warnEditNNC_ = true;
    std::unordered_map<std::uint64_t, Scalar> thermalHalfTrans_; //NB this is based on direction map size is ca 2*trans_ (diffusivity_)
    std::unordered_map<std::uint64_t, Scalar> halfTrans_; // directional, only filled when storeHalfTrans_
    bool storeHalfTrans_ = false;
    std::unordered_map<std::uint64_t, Scalar> diffusivity_;
    std::unordered_map<std::uint64_t, Scalar> dispersivity_;

    const LookUpData<Grid,GridView> lookUpData_;
    const LookUpCartesianData<Grid,GridView> lookUpCartesianData_;
};

namespace details {
    std::uint64_t isId(std::uint32_t elemIdx1, std::uint32_t elemIdx2);
    std::pair<std::uint32_t, std::uint32_t> isIdReverse(const std::uint64_t& id);
    std::uint64_t directionalIsId(std::uint32_t elemIdx1, std::uint32_t elemIdx2);

    // The rule of a dual-continuum grid for the Cartesian indices: the first half of them is the
    // matrix, the second half the fracture, and a cell and its twin are half the range apart.
    // It needs the Cartesian dimensions only, so it is available on every process.
    bool isFractureCell(const std::array<int,3>& cartDims, std::size_t cartIdx);
    bool isTwinPair(const std::array<int,3>& cartDims, std::size_t cartIdx1, std::size_t cartIdx2);
}

} // namespace Opm

#endif // OPM_TRANSMISSIBILITY_HPP
