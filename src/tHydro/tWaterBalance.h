/*******************************************************************************
 * TIN-based Real-time Integrated Basin Simulator (tRIBS)
 * Distributed Hydrologic Model
 *
 * Copyright (c) tRIBS Developers
 *
 * See LICENSE file in the project root for full license information.
 ******************************************************************************/

/***************************************************************************
**
**  tWaterBalance.h:   Header file for tWaterBalance Class
**
**  Storage/computation class for the components of the water balance
**  in each node and for the entire watershed.
**
***************************************************************************/

#ifndef TWATERBALANCE_H 
#define TWATERBALANCE_H

//=========================================================================
//
//
//                  Section 1: tWaterBalance Include Statements
//
//
//=========================================================================

#include "src/Headers/Inclusions.h"

//=========================================================================
//
//
//                  Section 2: tWaterBalance Class Definitions
//
//
//=========================================================================

class tWaterBalance
{
public:
  tWaterBalance();
  tWaterBalance(SimulationControl*,tMesh<tCNode> *,tInputFile &);
  ~tWaterBalance();

  void initializeVariables();
  void SetWaterBalance(tInputFile &);
  void DeleteWaterBalance();
  void CanopyBalance();
  void UnSaturatedBalance();
  void SaturatedBalance();
  void BasinStorage(double);
  void Print(double *);
  bool isFirstStep(double time) const
    { return fabs(time - unsStep/60.0) < 1.0e-6; }

  // Basin water-balance check (optional WBCHECK). Called once per model step
  // after all processes; see tWaterBalance.cpp.
  bool checkOn() const { return wbOpt > 0; }
  void CheckStep(double time, double dt, bool etiNow, bool gwNow, double gwStep);
  void FinishCheck();

protected:
  // Order of the per-rank accumulators and storage snapshot.
  enum { WB_P, WB_ET, WB_SUB, WB_SRF, WB_LATU, WB_LATG, WB_NF,
         WB_SOIL = 0, WB_CAN, WB_CANVF, WB_SNOW, WB_INTSNOW, WB_GWCARRY, WB_AREA, WB_NS };
  void StorageSnapshot(double *s);
  void ReportInterval(double time);

  int wbOpt;              // WBCHECK: 0 off, 1 on
  double wbInterval;      // WBCHECKINTERVAL [hr], whole ET steps
  double wbTol;           // WBTOL [mm of basin depth per reported interval]
  double wbFlux[WB_NF];   // fluxes since the last report [m3], this rank
  double wbS0[WB_NS];     // storage at the last report [m3], global (master)
  bool wbHaveS0;
  long wbSteps, wbRows, wbAlarms, wbStepsAtReport;
  double wbLastTime;
  double wbCumRes, wbMaxAbs, wbMaxTime, wbCumP, wbMaxSnow, wbMaxCum;
  long wbSnowRows;
  FILE *wbFile;
  char wbName[kName];

  tMesh<tCNode> *gridPtr;      
  SimulationControl *simCtrl; 

  int finalTime;
  double metStep, unsStep, satStep; //WR 12192023: rounding errors converting from double in .in to int here
  double etiStep;                   // Snow/ET step [hr]; see SetWaterBalance
  double *BasinStorages;
};

#endif

//=========================================================================
//
//
//                       End of tWaterBalance.h
//
//
//=========================================================================
