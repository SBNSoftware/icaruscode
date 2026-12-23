/**
 * @file   icaruscode/CRT/CRTUtils/TopCRTTimingTables.h
 * @brief  Top CRT timing tables shared by the hit reconstruction (CRTHitRecoAlg)
 *         and the detector simulation (CRTDetSimAlg).
 *
 * The Top CRT front-end time stamp depends on where the two strips cross
 * (light propagation to the SiPMs, `TopCRTSectorTimingCorr`) and on the
 * amount of light of the weakest of the four fibres of the two hit strips
 * (time walk, `TopCRTWalkCorrection()`). The reconstruction subtracts both;
 * the data-driven simulation adds them, so that the same tables close.
 */

#ifndef ICARUSCODE_CRT_CRTUTILS_TOPCRTTIMINGTABLES_H
#define ICARUSCODE_CRT_CRTUTILS_TOPCRTTIMINGTABLES_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <vector>

namespace icarus::crt {

  /// Data driven timing correction of the light propagation to the SiPM
  /// readout, sector by sector (sector = (maxz - 8) * 8 + maxx) [ns].
  /// These numbers refer to DocDB 29405 slide number 9.
  inline constexpr double TopCRTSectorTimingCorr[64] = {
      8.2, 7.0,  5.8,  4.5, 3.2,  1.9,  1.1,  0.7,  8.3,  7.3,  5.8,  4.7,  3.4,
      2.3, 1.5,  1.2,  9.0, 8.0,  6.6,  5.6,  4.6,  3.5,  3.4,  3.1,  10.0, 8.9,
      7.4, 6.6,  5.9,  5.0, 5.4,  4.7,  10.7, 9.9,  8.4,  7.7,  7.2,  6.6,  6.7,
      6.4, 11.7, 10.6, 9.2, 8.5,  8.4,  7.8,  8.1,  7.7,  12.5, 11.6, 10.2, 9.5,
      9.2, 8.9,  9.0,  8.8, 13.0, 12.3, 10.9, 10.5, 10.4, 9.8,  10.0, 9.7};

  /// Lower clipping of the weakest-fibre charge in the walk correction [PE].
  inline constexpr double TopCRTWalkQminFloor = 0.3;

  /**
   * Top CRT time walk correction [ns] for the faintest-fibre charge `qmin` [PE]
   * Returns 0 if `corr` is empty.
   */
  inline double TopCRTWalkCorrection(std::vector<double> const& edges,
                                     std::vector<double> const& corr,
                                     double qmin)
  {
    if (corr.empty()) return 0.;
    double const lnq = std::log(std::max(qmin, TopCRTWalkQminFloor));
    auto const it = std::upper_bound(edges.begin(), edges.end(), lnq);
    std::size_t bin =
      (it == edges.begin()) ? 0 : std::distance(edges.begin(), it) - 1;
    bin = std::min(bin, corr.size() - 1);
    return corr[bin];
  }

  /// Distance index of a fibre from its SiPMs (0 = at the SiPMs, 7 = far end, 23 cm steps);
  /// layer A (channels 0-15) is read at layer B strip 0, layer B at layer A strip 7.
  inline int TopCRTFibreDistanceIndex(bool inLayerA, int sA, int sB)
  { return inLayerA ? sB : 7 - sA; }

  /// Median of a Gaussian (0, `sigma`) plus an exponential delay of mean `tau` [ns].
  inline double TopCRTGaussExpMedian(double sigma, double tau)
  {
    if (tau <= 0.) return 0.;
    if (sigma <= 0.) return tau * std::log(2.);
    if (tau < 0.05 * sigma) return tau;   // nearly Gaussian, avoids overflow below
    auto const Phi = [](double z) { return 0.5 * std::erfc(-z / std::sqrt(2.)); };
    auto const cdf = [&](double x) {
      return Phi(x / sigma)
        - std::exp(-x / tau + 0.5 * sigma * sigma / (tau * tau)) * Phi(x / sigma - sigma / tau);
    };
    double lo = -5. * sigma, hi = 5. * sigma + 10. * tau;
    for (int i = 0; i < 100; ++i) {
      double const mid = 0.5 * (lo + hi);
      (cdf(mid) < 0.5 ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
  }

} // namespace icarus::crt

#endif // ICARUSCODE_CRT_CRTUTILS_TOPCRTTIMINGTABLES_H
