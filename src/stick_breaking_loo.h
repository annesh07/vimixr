#ifndef VIMIXR_STICK_BREAKING_LOO_H
#define VIMIXR_STICK_BREAKING_LOO_H

#include <cmath>
#include <vector>

// Expected counts of the collapsed stick-breaking prior, and the
// second-order expansion of its log-weights for a sample removed from them
class StickBreakingCounts {
public:
  // ea, va: mean and variance of the concentration parameter alpha
  StickBreakingCounts(const int T0, const double ea, const double va)
    : T0_(T0), ea_(ea), va_(va), eni_(T0, 0.0),
      vni_(T0, 0.0), enj_(T0, 0.0), vnj_(T0, 0.0) {}

  // adds (sign = 1) or removes (sign = -1) a sample with probabilities p
  void move(const double* p, const double sign) {
    double cum = 0.0;
    for (int k = 0; k < T0_; k++) {
      cum += p[k];
      eni_[k] += sign * p[k];
      vni_[k] += sign * (p[k] * (1.0 - p[k]));
      enj_[k] += sign * (1.0 - cum);
      vnj_[k] += sign * (cum * (1.0 - cum));
    }
  }

  // log-weights of the clusters for a sample removed from the counts
  void log_prior(double* lp) const {
    double p21cum = 0.0;
    for (int k = 0; k < T0_; k++) {
      const double tot = 1.0 + eni_[k] + enj_[k] + ea_;
      const double vge = k > 0 ? vnj_[k - 1] : 0.0;
      const double vtot = 0.5 * (vge + va_) / (tot * tot);
      const double p20 = std::log(1.0 + eni_[k]) -
        0.5 * vni_[k] / ((1.0 + eni_[k]) * (1.0 + eni_[k])) - std::log(tot) + vtot;
      lp[k] = p20 + p21cum;
      const double p21 = std::log(ea_ + enj_[k]) -
        0.5 * (vnj_[k] + va_) / ((ea_ + enj_[k]) * (ea_ + enj_[k])) -
        std::log(tot) + vtot;
      p21cum += p21;
    }
  }

private:
  const int T0_;
  const double ea_, va_;
  std::vector<double> eni_, vni_, enj_, vnj_;
};

#endif
