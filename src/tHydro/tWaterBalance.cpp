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
**  tWaterBalance.cpp:   Function file for tWaterBalance Class 
**                      (see tWaterBalance.h)
**
***************************************************************************/

#include "src/tHydro/tWaterBalance.h"
#include "src/Headers/globalIO.h"
#ifdef PARALLEL_TRIBS
#include "src/tParallel/tParallel.h"
#endif

//=========================================================================
//
//
//                  Section 1: tWaterBalance Constructors/Destructors
//
//
//=========================================================================
tWaterBalance::tWaterBalance()
{
	gridPtr = 0;
	simCtrl = 0;
	BasinStorages = 0;
	wbOpt = 0;
	wbFile = 0;
}

tWaterBalance::tWaterBalance(SimulationControl *simCtrPtr,tMesh<tCNode> *gridRef,
							 tInputFile &infile )
{ 
	gridPtr = gridRef;
	simCtrl = simCtrPtr;
	SetWaterBalance(infile);
}

tWaterBalance::~tWaterBalance()
{
	if (wbFile) fclose(wbFile);
	DeleteWaterBalance();
	Cout<<"tWaterBalance Object has been destroyed..."<<endl;
}

void tWaterBalance::SetWaterBalance(tInputFile &infile)
{
	initializeVariables(); 
	
	metStep = infile.ReadItem(metStep, "METSTEP");
	unsStep = infile.ReadItem(unsStep, "TIMESTEP");
	satStep = infile.ReadItem(satStep, "GWSTEP");

	// Snow/ET step in hours, mirroring tRunTimer's etistep = min(METSTEP,
	// RAININTRVL). Read here rather than taken from the timer because this
	// class already sources its other steps straight from the input file.
	// Used to convert the per-step melt depth carried on the node into a rate. CJC2026
	double dtRain = 0.0;
	dtRain = infile.ReadItem(dtRain, "RAININTRVL"); // hours
	etiStep = (dtRain >= metStep/60.0) ? metStep/60.0 : dtRain;

	// Optional basin water-balance check. Absent = off (original output).
	//   WBCHECK          0 off, 1 compute the basin budget every model step
	//   WBCHECKINTERVAL  hours between rows of <OUTFILENAME>_wb.csv; a whole number of
	//                    ET/interception steps (default: one ET step)
	//   WBTOL            alarm when |residual| of a row exceeds this, mm of basin depth (default 0.01)
	wbOpt = 0; wbInterval = etiStep; wbTol = 0.01;
	if (infile.IsItemIn("WBCHECK")) wbOpt = infile.ReadItem(wbOpt, "WBCHECK");
	if (wbOpt != 0 && wbOpt != 1) {
		cerr << "\nError: WBCHECK must be 0 or 1." << endl;
		exit(2);
	}
	if (infile.IsItemIn("WBCHECKINTERVAL")) wbInterval = infile.ReadItem(wbInterval, "WBCHECKINTERVAL");
	if (infile.IsItemIn("WBTOL")) wbTol = infile.ReadItem(wbTol, "WBTOL");
	// Interception fills the canopy with a whole ET step's rain at the start of
	// that step while precipitation is counted every model step, so the budget
	// closes only over whole ET steps.
	{
		double k = wbInterval/etiStep;
		if (!(wbInterval > 0.0) || fabs(k - floor(k + 0.5)) > 1.0e-6 || !(wbTol > 0.0)) {
			cerr << "\nError: WBCHECKINTERVAL must be a positive multiple of the ET step ("
			     << etiStep << " h) and WBTOL must be > 0." << endl;
			exit(2);
		}
	}
	for (int i = 0; i < WB_NF; i++) wbFlux[i] = 0.0;
	for (int i = 0; i < WB_NS; i++) wbS0[i] = 0.0;
	wbHaveS0 = false;
	wbSteps = wbRows = wbAlarms = wbStepsAtReport = 0;
	wbLastTime = 0.0;
	wbCumRes = wbMaxAbs = wbMaxTime = wbCumP = wbMaxSnow = wbMaxCum = 0.0;
	wbSnowRows = 0;
	wbFile = 0;
	wbName[0] = '\0';
	if (wbOpt) {
		char base[kName];
		infile.ReadItem(base, "OUTFILENAME");
		snprintf(wbName, sizeof(wbName), "%s_wb.csv", base);
		Cout << "Basin water-balance check on: " << wbName << ", every "
		     << wbInterval << " h, alarm above " << wbTol << " mm" << endl;
	}

	return;
}

void tWaterBalance::DeleteWaterBalance()
{ 
	delete [] BasinStorages; 
	return;
}

//=========================================================================
//
//
//                  Section 2: tWaterBalance Functions
//
//
//=========================================================================


/***************************************************************************
**
** tWaterBalance::initializeVariables() Function
**
**
***************************************************************************/
void tWaterBalance::initializeVariables()
{
	BasinStorages = new double[6];
	for (int ct=0;ct<6;ct++)
		BasinStorages[ct] = 0.0;
	return;
}


//=========================================================================
//
//
//                  Section 2: Node Balance Functions
//
//
//=========================================================================


/***************************************************************************
**
** tWaterBalance::CanopyBalance() Function
**
** This function calculates the canopy storage for each computational node
** based on the amount of intercepted water and the evaporation loss from
** this storage.
**
**   DelI = Int - E
**      DelI = Change in Storage (mm/hr)
**      Int = Canopy Interception Rate (mm/hr)
**      E = Wet Canopy Evaporation (mm/hr)
** 
**   S = S+ DelI*dt*A/1000
**      S = Canopy Storage (m3)
**      dt = Time interval of meteorological scheme (hr)
**      A = Voronoi area (m2)
**
***************************************************************************/
void tWaterBalance::CanopyBalance()
{
	tCNode * cNode;
	tMeshListIter<tCNode> nodeIter(gridPtr->getNodeList());
	cNode = nodeIter.FirstP();
	
	double DelI, Int, E, dt, A, CS;
	
	dt = metStep/60.0;
	
	while(nodeIter.IsActive()){
		E = cNode->getEvapWetCanopy();
		Int = cNode->getInterceptLoss();
		A = cNode->getVArea();
		
		DelI = Int - E;
		
		// SKYnGM2008LU
		//cNode->setCanopyStorage(CS);

		CS = cNode->getCanopyStorVol() + DelI*dt*A/1000.0; // WR 12192023: Should this be scaled by vegetated fraction of cell?
		cNode->setCanopyStorVol(CS);

		cNode = nodeIter.NextP();
	}
	return;
}

/***************************************************************************
**
** tWaterBalance::UnSaturatedBalance() Function
**
** This function calculates the moisture storage in the unsaturated zone for 
** each computational node based on the amount of runoff, the evaporation loss,
** the infiltration and the lateral unsaturated flows.
**
**   DelU = Inf + QUin - QUout - Rech - ET - Run
**      DelU = Change in Storage (mm/hr)
**      Inf = Infiltration Rate (mm/hr) 
**      QUin = Lateral Flow In (mm/hr)
**      QUout = Lateral Flow Out (mm/hr)
**      ET = Evapotranspiration (mm/hr)
**      Rech = Recharge rate (mm/hr)
**      Run = Runoff from Unsaturated Zone (mm/hr)
** 
**   S = S+ DelU*dt*A/1000
**      S = Unsaturated Storage (m3)
**      dt = Time interval of unsaturated scheme (hr)
**      A = Voronoi area (m2)
**
***************************************************************************/
void tWaterBalance::UnSaturatedBalance()
{
	tCNode * cNode;
	tMeshListIter<tCNode> nodeIter(gridPtr->getNodeList());
	cNode = nodeIter.FirstP();
	
	double DelU, Inf, ET, Rech, QUin, QUout, Run, A, dt, USS, Melt, dMu;
	
	dt = unsStep/60.0;
	
	while(nodeIter.IsActive()){
		QUin = cNode->getUnSatFlowIn();
		QUout = cNode->getUnSatFlowOut();
		Rech = cNode->getRecharge();
		Run = cNode->getSrf()/unsStep;
		A = cNode->getVArea();
		Inf = cNode->getNetPrecipitation();
        // getLiqRouted() is the melt DEPTH released over the snow/ET step [cm];
        // dividing by the step length gives the rate. CJC2026
        Melt = cNode->getLiqRouted()*10.0/etiStep;

        if(cNode->getLiqWE() + cNode->getIceWE() > 1e-4){
            Inf = Melt; //WR 12192023: snow on the ground Inf set to Melt
        }
        else{
            Inf = Inf+Melt; //WR 12192023: otherwise combined
        }


		ET = cNode->getEvapSoil()+cNode->getEvapDryCanopy();
		
		DelU = Inf + QUin - QUout - Rech - ET - Run;
		USS =  cNode->getUnSaturatedStorage() + DelU*dt*A/1000.0;
		cNode->setUnSaturatedStorage(USS);

        //WR 12192023: put check to error out if that chaning in total moisture above the water table (Mu) varies from the DelU by specified amount
        dMu = cNode->getMuNew()-cNode->getMuOld();
//        if (fabs(dMu-DelU*dt) > 10){
//            cerr<<"Change in total moisture above the water table, exceeds combined lateral and vertical fluxes by 1% of 1 mm."<<endl;
//        }



		cNode = nodeIter.NextP();
	}
	return;
}

/***************************************************************************
**
** tWaterBalance::SaturatedBalance() Function
**
** This function calculates the moisture storage in the saturated zone for 
** each computational node based on the amount of exfiltration, the recharge
** from the unsaturated zone and the lateral saturated flows.
**
**   DelG = Rech + QSTin - QSTout - Ex  [m3/hr]
**      DelG = Change in Storage (m3/hr)
**      Exf = Exfiltration rate (mm/hr) 
**      QSTin = Lateral Flow In (m3/hr)
**      QSTout = Lateral Flow Out (m3/hr)
**      Rech = Recharge rate (mm/hr)
** 
**   S = S+ DelG*dt*A/1000
**      S = Saturated Storage (m3)
**      dt = Time interval of saturated scheme (hr)
**      A = Voronoi area (m2)
** 
** Note: Exfiltration given by subsurface runoff
**
***************************************************************************/
void tWaterBalance::SaturatedBalance()
{
	tCNode * cNode;
	tMeshListIter<tCNode> nodeIter(gridPtr->getNodeList());
	cNode = nodeIter.FirstP();
	
	double DelG, Rech, QSTin, QSTout, Exf, A, dt, SS;
	
	dt = satStep/60.0;
	
	while(nodeIter.IsActive()){
		QSTin = cNode->getQgwIn() * 1.0E-9; //convert from mm3/hr to m3/hr
		QSTout = cNode->getQgwOut() * 1.0E-9;
		Rech = cNode->getRecharge();
		Exf = cNode->getSrf()/satStep;
		A =  cNode->getVArea();
		
		// Convert Rech, Exf from mm/hr to m3/hr
		DelG = QSTin - QSTout + (Rech - Exf)*A/1000.0;  
		SS =  cNode->getSaturatedStorage() + DelG*dt;
		cNode->setSaturatedStorage(SS);
		
		cNode = nodeIter.NextP();
	}
	return;
}

//=========================================================================
//
//
//                  Section 4: Watershed Balance Functions
//
//
//=========================================================================

/***************************************************************************
**
** tWaterBalance::BasinStorage Function
**
** This function computes the total basin storage for each of the land
** surface stores. 
**
** BasinRainfall (m3/hr) = Rainfall(mm/hr) * Area (m2)/1000.0
** BasinEvaporation (m3/hr) = (CanopyE + SurfaceE) (mm/hr) * Area (m2)/1000.0
** BasinUnsaturated (m3)
** BasinSaturated (m3)
**
***************************************************************************/
void tWaterBalance::BasinStorage( double time )
{
	tCNode * cNode;
	tMeshListIter<tCNode> nodeIter(gridPtr->getNodeList());
	cNode = nodeIter.FirstP();
	
	double BasinCanopy, BasinUnSaturated, BasinSaturated,BasinUnSaturated_old, BasinSaturated_old;
	double BasinRainfall, BasinEvaporation, BasinRunoff;
    double Balance;
	
	BasinCanopy = BasinUnSaturated = BasinRunoff = 0.0;
	BasinSaturated = BasinRainfall = BasinEvaporation = 0.0;
    BasinSaturated_old = BasinUnSaturated_old = 0.0;

    Balance = 0;
	
	// Storages are snapshots summed over ALL nodes (the previous '=' kept
	// only the last node). Soil depths are slope-normal, so their volume is
	// depth * VArea / cos(slope); canopy storage refers to the vegetated
	// fraction and is weighted by it.
	while(nodeIter.IsActive()){
		double A = cNode->getVArea()/1000.0;
		double s = cNode->getFlowEdg()->getSlope();
		double cs = (s > 0.0) ? 1.0/sqrt(1.0 + s*s) : 1.0;
		BasinCanopy += cNode->getCanStorage()*cNode->getVegFraction()*A;
		BasinRainfall += cNode->getRain()*A * unsStep/60.0;
		BasinEvaporation+= cNode->getEvapoTrans()*A* unsStep/60.0;
		BasinRunoff += cNode->getSrf()*A;
		BasinUnSaturated_old += cNode->getMuOld()*A/cs;
		BasinSaturated_old += cNode->getThetaS()*(cNode->getBedrockDepth() - cNode->getNwtOld())*A/cs;
		BasinUnSaturated += cNode->getMuNew()*A/cs;
		BasinSaturated += cNode->getThetaS()*(cNode->getBedrockDepth() - cNode->getNwtNew())*A/cs;
		cNode = nodeIter.NextP();
	}

//    while(nodeIter.IsActive()){ //  in mm
//        //WR 12192023: set stores to snapshots in time, not cumulative values, (i.e. removed +=)
//        BasinCanopy = cNode->getCanStorage();//WR 12192023:  Needs to be scaled by veg fract?
//        BasinRainfall += cNode->getRain()* unsStep/60.0;
//        BasinEvaporation+= cNode->getEvapoTrans()* unsStep/60.0;//WR 12192023: All ready scaled with vegetation fraciton
//        BasinRunoff += cNode->getSrf();
//        BasinUnSaturated_old = cNode->getMuOld();
//        BasinSaturated_old = cNode->getThetaS()*(cNode->getBedrockDepth() - cNode->getNwtOld());
//        BasinUnSaturated = cNode->getMuNew();
//        BasinSaturated = cNode->getThetaS()*(cNode->getBedrockDepth() - cNode->getNwtNew()); //WR 12192023:  Needs to be scaled with porosity correct?
//        cNode = nodeIter.NextP();
//    }

    Balance = BasinRainfall-BasinEvaporation-BasinRunoff-(BasinSaturated-BasinSaturated_old+BasinUnSaturated-BasinUnSaturated_old+BasinCanopy-BasinStorages[2]);

    //WR 12192023: Set statement to check water balance error is above some acceptable threshold, in this case set to 1 m
//    if (fabs(Balance) > 0.1){
//        cerr << "Water balance error is above 1m^3: " << std::setprecision(5) << Balance << endl;
//    }

    BasinStorages[0] += BasinRainfall;
	BasinStorages[1] += BasinEvaporation;
	BasinStorages[2] = BasinCanopy;
	BasinStorages[3] = BasinUnSaturated;
	BasinStorages[4] = BasinSaturated;
	BasinStorages[5] += BasinRunoff;
	
	if(fabs(time - unsStep/60.0) < 1.0e-6){
#ifdef PARALLEL_TRIBS
        double* totals = tParallel::sum(BasinStorages, 6);
        if (tParallel::isMaster()) {
            cout << "\n\tInitial Estimates";
            Print(totals);
        }
        delete[] totals;
#else
        cout << "\n\tInitial Estimates";
        Print(BasinStorages);
#endif
	}
	return;
}

/***************************************************************************
**
** Basin water-balance check (WBCHECK = 1)
**
** Every model step, after all processes, this adds the step's fluxes over the
** local nodes. At each report time it takes a storage snapshot and writes
**
**   residual = P - ET - SUB - SRF + LATU + LATG - (S - S_prev)
**
** in mm of basin depth (volume / total Voronoi area) to <OUTFILENAME>_wb.csv,
** and warns when |residual| > WBTOL. Rows end with the model step that runs
** an ET/interception step (End_hr), so each holds whole ET steps: interception
** and snow update their stores for the coming ET step all at once there. The
** first model step only sets the starting storage.
**
**   P     rain + snow reaching the node (getRain, mm/h)
**   ET    evapotranspiration incl. wet-canopy evaporation (getEvapoTrans, mm/h)
**   SUB   snowpack sublimation + evaporation + canopy-snow sublimation, taken
**         on ET/interception steps (getSnSub, getSnEvap, getIntSub; cm, <0 = loss)
**   SRF   surface runoff generated this step (getSrf, mm per step); leaves the
**         hillslope for the channel, so this checks the land part only
**   LATU  net unsaturated lateral flow into the local nodes (Qpin - Qpout);
**         sums to the flow lost across the domain boundary
**   LATG  net saturated lateral flow (GwaterChng) on groundwater steps
**   S     soil column Mu + theta_s (Db - Nwt), slope-normal, / cos(slope);
**         canopy liquid; ground and canopy snow; deferred GW volume (gwCarry)
**
** Canopy liquid storage (CanStorage) refers to the vegetated fraction, so the
** residual uses it weighted by that fraction; the unweighted change is also
** written. Rows with snow (Snow = 1) are written but not alarmed; see
** ReportInterval. In MPI each rank sums its own nodes and the
** master reduces at report times, so the cost is one node loop per step and
** one reduction per row.
**
***************************************************************************/
void tWaterBalance::StorageSnapshot(double *s)
{
	for (int i = 0; i < WB_NS; i++) s[i] = 0.0;
	tMeshListIter<tCNode> nodeIter(gridPtr->getNodeList());
	for (tCNode *cn = nodeIter.FirstP(); nodeIter.IsActive(); cn = nodeIter.NextP()) {
		double A = cn->getVArea()/1000.0;            // mm * m2 -> m3
		double sl = cn->getFlowEdg()->getSlope();
		double cs = (sl > 0.0) ? 1.0/sqrt(1.0 + sl*sl) : 1.0;
		double soil = cn->getMuNew() + cn->getThetaS()*(cn->getBedrockDepth() - cn->getNwtNew());
		s[WB_SOIL]    += soil*A/cs;
		s[WB_CAN]     += cn->getCanStorage()*A;
		s[WB_CANVF]   += cn->getCanStorage()*cn->getVegFraction()*A;
		s[WB_SNOW]    += (cn->getLiqWE() + cn->getIceWE())*10.0*A;  // cm -> mm
		s[WB_INTSNOW] += cn->getIntSWE()*10.0*A;
		s[WB_GWCARRY] += cn->getGwCarry()/1000.0;    // mm * m2 -> m3
		s[WB_AREA]    += cn->getVArea();
	}
}

void tWaterBalance::CheckStep(double time, double dt, bool etiNow, bool gwNow, double gwStep)
{
	if (!wbOpt) return;

	if (!wbHaveS0) {
		// Baseline: state after the first step. Fluxes count from the next step.
		double s[WB_NS];
		StorageSnapshot(s);
#ifdef PARALLEL_TRIBS
		double *g = tParallel::sum(s, WB_NS);
		for (int i = 0; i < WB_NS; i++) wbS0[i] = g[i];
		delete [] g;
#else
		for (int i = 0; i < WB_NS; i++) wbS0[i] = s[i];
#endif
		wbHaveS0 = true;
#ifdef PARALLEL_TRIBS
		if (tParallel::isMaster())
#endif
		{
			wbFile = fopen(wbName, "w");
			if (!wbFile) {
				cerr << "\nError: cannot open " << wbName << endl;
				exit(2);
			}
			fprintf(wbFile, "End_hr,P_mm,ET_mm,Sub_mm,Srf_mm,LatUnsat_mm,LatGW_mm,"
			        "dSoil_mm,dCanopy_mm,dCanopyVegFrac_mm,dSnow_mm,dCanopySnow_mm,dGWCarry_mm,"
			        "Residual_mm,CumResidual_mm,CumP_mm,Snow\n");
		}
		return;
	}

	tMeshListIter<tCNode> nodeIter(gridPtr->getNodeList());
	for (tCNode *cn = nodeIter.FirstP(); nodeIter.IsActive(); cn = nodeIter.NextP()) {
		double A = cn->getVArea()/1000.0;
		wbFlux[WB_P]    += cn->getRain()*dt*A;
		wbFlux[WB_ET]   += cn->getEvapoTrans()*dt*A;
		wbFlux[WB_SRF]  += cn->getSrf()*A;
		wbFlux[WB_LATU] += (cn->getQpin() - cn->getQpout())*1.0E-9*dt;   // mm3/h -> m3
		if (etiNow)
			wbFlux[WB_SUB] -= (cn->getSnSub() + cn->getSnEvap() + cn->getIntSub())*10.0*A;
		if (gwNow)
			wbFlux[WB_LATG] += cn->getGwaterChng()*1.0E-9*gwStep;
	}
	wbSteps++;
	wbLastTime = time;

	// A row ends with the ET/interception step at a multiple of the interval.
	double k = time/wbInterval;
	if (fabs(k - floor(k + 0.5)) > 1.0e-6) return;
	ReportInterval(time);
}

void tWaterBalance::ReportInterval(double time)
{
	double v[WB_NF + WB_NS];
	for (int i = 0; i < WB_NF; i++) v[i] = wbFlux[i];
	StorageSnapshot(v + WB_NF);
	for (int i = 0; i < WB_NF; i++) wbFlux[i] = 0.0;
	wbStepsAtReport = wbSteps;
#ifdef PARALLEL_TRIBS
	double *g = tParallel::sum(v, WB_NF + WB_NS);
	for (int i = 0; i < WB_NF + WB_NS; i++) v[i] = g[i];
	delete [] g;
	if (!tParallel::isMaster()) return;
#endif
	double *f = v, *s = v + WB_NF;
	double toMM = (s[WB_AREA] > 0.0) ? 1000.0/s[WB_AREA] : 0.0;   // m3 -> mm of basin depth
	double d[WB_NS];
	for (int i = 0; i < WB_NS; i++) d[i] = s[i] - wbS0[i];
	double dS = d[WB_SOIL] + d[WB_CANVF] + d[WB_SNOW] + d[WB_INTSNOW] + d[WB_GWCARRY];
	// Snow rows: the snow model moves water between its stores and the soil
	// across ET steps (canopy snow drops by more than ground snow gains plus
	// sublimation and the rest returns later), so a single row there need not
	// close although the totals do. Those rows are reported, not alarmed.
	bool snowRow = fabs(d[WB_SNOW]) + fabs(d[WB_INTSNOW]) + fabs(f[WB_SUB]) > 0.0
	               || s[WB_SNOW] > 0.0 || s[WB_INTSNOW] > 0.0;
	double res = (f[WB_P] - f[WB_ET] - f[WB_SUB] - f[WB_SRF] + f[WB_LATU] + f[WB_LATG] - dS)*toMM;
	wbCumRes += res;
	wbCumP += f[WB_P]*toMM;
	wbRows++;
	if (snowRow) {
		wbSnowRows++;
		if (fabs(res) > wbMaxSnow) wbMaxSnow = fabs(res);
	}
	else if (fabs(res) > wbMaxAbs) { wbMaxAbs = fabs(res); wbMaxTime = time; }
	if (fabs(wbCumRes) > wbMaxCum) wbMaxCum = fabs(wbCumRes);
	if (!snowRow && fabs(res) > wbTol) {
		if (wbAlarms < 20)
			cerr << "\nWARNING: basin water-balance residual " << res << " mm at hour "
			     << time << " exceeds WBTOL " << wbTol << " mm (see " << wbName << ")" << endl;
		else if (wbAlarms == 20)
			cerr << "\nWARNING: further water-balance alarms are counted, not printed." << endl;
		wbAlarms++;
	}
	if (wbFile)
		fprintf(wbFile, "%.6f,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%d\n",
		        time, f[WB_P]*toMM, f[WB_ET]*toMM, f[WB_SUB]*toMM, f[WB_SRF]*toMM,
		        f[WB_LATU]*toMM, f[WB_LATG]*toMM, d[WB_SOIL]*toMM, d[WB_CAN]*toMM,
		        d[WB_CANVF]*toMM, d[WB_SNOW]*toMM, d[WB_INTSNOW]*toMM, d[WB_GWCARRY]*toMM,
		        res, wbCumRes, wbCumP, snowRow ? 1 : 0);
	for (int i = 0; i < WB_NS; i++) wbS0[i] = s[i];
}

void tWaterBalance::FinishCheck()
{
	if (!wbOpt || !wbHaveS0) return;
	// Report any steps after the last full interval (same on every rank).
	if (wbSteps > wbStepsAtReport) ReportInterval(wbLastTime);
#ifdef PARALLEL_TRIBS
	if (!tParallel::isMaster()) return;
#endif
	if (wbFile) { fclose(wbFile); wbFile = 0; }
	cout << "\n-----------------------------------"
	     << "\n Basin water-balance check (" << wbName << ")"
	     << "\n Rows: " << wbRows << ", steps: " << wbSteps
	     << "\n Cumulative residual: " << wbCumRes << " mm on " << wbCumP << " mm of precipitation"
	     << "\n Largest |cumulative residual| during the run: " << wbMaxCum << " mm"
	     << "\n Snow-free rows: largest residual " << wbMaxAbs << " mm at hour " << wbMaxTime
	     << "; " << wbAlarms << " above WBTOL (" << wbTol << " mm)"
	     << "\n Rows with snow (not alarmed): " << wbSnowRows << ", largest residual " << wbMaxSnow << " mm"
	     << "\n-----------------------------------\n" << endl;
}

//=========================================================================
//
//
//                  Section 5: Output Functions
//
//
//=========================================================================
void tWaterBalance::Print(double * array)
{
	cout<<"\n-----------------------------------";
	cout<<"\n tRIBS Water Balance Calculations";
	cout<<"\n\n Basin Rainfall = " <<array[0]<<" (m3)";
	cout<<"\n Basin Evaporation = "<<array[1]<<" (m3)";
	cout<<"\n Basin Runoff = "<<array[5]<<" (m3)";
	cout<<"\n Basin Canopy Storage = "<<array[2]<<" (m3)";
	cout<<"\n Basin Unsaturated Zone Storage = "<<array[3]<<" (m3)";
	cout<<"\n Basin Saturated Zone Storage = "<<array[4]<<" (m3)";
	cout<<"\n-----------------------------------\n\n\n";
	return;
}

//=========================================================================
//
//
//                       End of tWaterBalance.cpp
//
//
//=========================================================================
