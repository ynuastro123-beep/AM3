/**
 * @file Acceleration.h
 * @date 2023-04-17
 * This class is used to implement lepton and hadron accelerations 
 */

#ifndef ACCELERATION_H
#define ACCELERATION_H
#include <string>
#include <vector>

using std::vector;
using std::string;

#include "global_defs.h"
#include "RunParams.h"
#include "AM3Arrays.h"


class Acc
{
    /**
   * This class can be used to implement electron and proton accelerations
   * Parameters `electron_accel_factor_for_emax_estimate` and `proton_accel_factor_for_emax_estimate` are need to get leptonic and hadronic
   * acceleration time scales
   * 
   */
  private:
    const RunParams &rp;
    AM3Arrays &dat;

  public:
    Acc(RunParams &rp, AM3Arrays &dat, bool verbose);

    bool verbose;
    double k_acc;
    double AAClepBohm(int);  //! return lepton acceleration rate at energy index [int] i
    double AAChadBohm(int);  //! return hadron acceleration rate at energy index [int] i
};

#endif
