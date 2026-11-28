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
**  tRunTimer.cpp: Functions for class tRunTimer
**
***************************************************************************/

#include "src/tSimulator/tRunTimer.h"
#include "src/Headers/globalFns.h"
#include "src/Headers/globalIO.h"

//=========================================================================
//
//
//                  Section 1: tRunTimer Constructors/Destructors
//
//
//=========================================================================

/*****************************************************************************
** 
**  tRunTimer::tRunTimer()
**
**  A default constructor
**  A constructor that sets the run duration and output interval 
**  (and if desired sets the option to print time steps to stdout; 
**  A constructor that reads run duration and output interval from a 
**  tInputFile object 
**
*****************************************************************************/

// Default Constructor
tRunTimer::tRunTimer()
{	
	currentTime = 0;
	endTime = 1;
	outputInterval = 1;
	SPOutputInterval = 0;
	nextOutputTime = 0;
	nextSPOutputTime = 0;
	tstep = 0;
}

tRunTimer::tRunTimer( double duration, int opint )
{
	currentTime = 0;
	endTime = duration;
	outputInterval = opint;
	SPOutputInterval = 0;
	nextOutputTime = 0;
	nextSPOutputTime = 0;
	tstep = 0;
}

tRunTimer::tRunTimer( tInputFile &infile )
{
	int  cum = 0;
	int tmp[] = { 0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};

	for (int k=0; k < 13; k++) {  // Initialization of arrays
		cum += tmp[k];
		days[k] = tmp[k]; 
		cumdays[k] = cum;
	}
	InitializeTimer( infile );
	
}

void tRunTimer::InitializeTimer( tInputFile &infile )
{
	char namos[50];
	
	// Start Time
	if (infile.IsItemIn( "STARTDATE" ))
		infile.ReadItem( namos, "STARTDATE" );
	else if (infile.IsItemIn( "STARTINGDATETIME" ))
		infile.ReadItem( namos, "STARTINGDATETIME" );
	else {
		cerr<<"\nThe start date is not specified"
		<<"\nCorrect the .in file and re-run the model"<<endl;
		exit(2);
	}

	minuteS = 0; // GMnSKY2008MLE

	sscanf(namos, "%02d/%02d/%04d/%02d/%02d",
		   &monthS,&dayS,&yearS,&hourS,&minuteS);
	
	if (fabs((float)minuteS) > 60)
		minuteS = 0;
	
	minute = minuteRn = minuteS;
	hour   = hourRn   = hourS;
	day    = dayRn    = dayS;
	month  = monthRn  = monthS;
	year   = yearRn   = yearS;
	
	// if (hour > 24 || day > days[month] || day<0 || month>12 || month<0) {
	if (hour > 24 || day > days[month] || day<1 || month>12 || month<1) { // SKYnGM2008LU: check also later if hour > 23, and maybe add hour <0
		cout << "\nError: Check hours & dates of input data\n";
		cout <<"Exiting Program...\n"<<endl;
		exit(2);
	}
	
	Cout<<"\nStart TIME: \tYEAR"<<"\tMONTH"<<"\tDAY"
		<<"\tHOUR"<<"\tMINUTE"<<endl;
	Cout<<"\t\t"<<yearS<<"\t"<<monthS<<"\t"<<dayS<<"\t"<<hourS<<"\t"<<minuteS<<endl;
	
	// End Time
	endTime = infile.ReadItem( endTime, "RUNTIME" ); 
	Cout<<"\nTotal TIME:\t "<<endTime<<" hours";
	
	currentTime = 0; 
	for (int i=0; i<(int)endTime; i++)
		correctCalendarTime(i + 1.0, 1.0, &minute, &hour, &day, &month, &year);
	
	Cout<<"\n\nEnd TIME: \tYEAR"<<"\tMONTH"<<"\tDAY"
	    <<"\tHOUR"<<"\tMINUTE"<<endl;
	Cout<<"\t\t"<<year<<"\t"<<month<<"\t"<<day<<"\t"<<hour<<"\t"<<minute<<endl;
	
	minute= minuteS; 
	hour  = hourS;
	day   = dayS;    
	month = monthS;
	year  = yearS;
	
	// Output time steps 
	
	outputInterval = infile.ReadItem( outputInterval, "OPINTRVL" );
	Cout<<"\nOutput INTERVAL: \t\t\t"<<outputInterval<<" hours"<<endl;
	
	SPOutputInterval = infile.ReadItem( SPOutputInterval, "SPOPINTRVL" );
	Cout<<"\nSpatial Output INTERVAL: \t\t"<<SPOutputInterval<<" hours"<<endl;
	
	// Rainfall time steps and increments
	
	dtRain = infile.ReadItem(dtRain, "RAININTRVL");
	Cout<<"Rainfall Input TIME STEP: \t\t"<<dtRain<<" hours"<<endl;
	
	if ( (dtRain > 1) && (ceil(dtRain) != floor(dtRain)) ) {
		cout<<"\nError: Rainfall time increment larger than 1 hour "
		<<"must be multiple of 1 hour, e.g. 2, 3, 5, 10, etc."<<endl;
		cout<<"Exiting program..."<<endl;
		exit(2);}
	
	else if ( (dtRain < 1) && !isMultiple(1.0, dtRain) ) {
		cout<<"\nError: Rainfall time increment less than 1 hour "
		//<<"must correspond to one of its multiples, e.g. 0.25, 0.5, etc."<<endl;
		<<"must correspond to one of its divisors, e.g. 0.25, 0.5, etc."<<endl; // SKYnGM2008LU
		cout<<"Exiting program..."<<endl;
		exit(2);}
	
	metstep = infile.ReadItem( metstep, "METSTEP");
	Cout <<"Meteorological Input TIME STEP: \t"<<metstep/60.<<" hours"<<endl;
	metstep /= 60.;
	
	// Computation Time Steps
	
	tstep = infile.ReadItem( tstep, "TIMESTEP");
	Cout<<"Unsaturated zone TIME STEP: \t\t"<<tstep<<" minutes"<<endl;
	tstep /= 60.;
	
	gwatstep = infile.ReadItem( gwatstep, "GWSTEP"); 
	Cout<<"Saturated Zone TIME STEP: \t\t"<<gwatstep<<" minutes"<<endl;
	gwatstep /= 60.;
	
	// Select minimum of rainfall, met time step for ET/I
	// if (dtRain > metstep)
	if (dtRain >= metstep) // SKY2008Snow 
		etistep = metstep;
	else
		etistep = dtRain;

	// Every event interval must be a whole number of model time steps;
	// otherwise forcing, ET and groundwater updates are skipped or shifted.
	{
		struct { const char* name; double v; } chk[] = {
			{"METSTEP", metstep}, {"GWSTEP", gwatstep},
			{"RAININTRVL", dtRain}, {"ET/interception step", etistep} };
		if (tstep <= 0.0) {
			cerr << "\nError: TIMESTEP must be positive." << endl;
			exit(2);
		}
		for (auto &c : chk) {
			if (c.v <= 0.0 || !isMultiple(c.v, tstep)) {
				cerr << "\nError: " << c.name << " (" << c.v*60.0 << " min) is not a "
				     << "whole multiple of TIMESTEP (" << tstep*60.0 << " min)." << endl;
				exit(2);
			}
		}
	}

	// Adjustments to Time with Rainfall Input
	
	double help;
	help = 0.0;  
	
	startHour = help;
	currentTime = help;
	previousStep = 0.0;
	rainStep = metStepIndex = etStepIndex = 0;
	RainTime = currentTime;
	// Advance Rain Time
	addRainTime(); 
	
	endTime += help;
	nextOutputTime = help + outputInterval;
	nextSPOutputTime = help + SPOutputInterval;
	
	//Initialize met time as tstep to get first hour
	MetTime = EtITime = tstep;
	
}

//=========================================================================
//
//
//                  Section 2: tRunTimer Functions
//
//
//=========================================================================

/*****************************************************************************
**  
**  tRunTimer::addRainTime()
**  
**  Increments RainTime by period between successive input rainfall files. 
**
*****************************************************************************/
void tRunTimer::addRainTime()
{
	double minutet;  //Local minute as double
	
	RainTime = startHour + (++rainStep) * dtRain;
	correctCalendarTime(RainTime, dtRain, &minuteRn, 
						&hourRn, &dayRn, &monthRn, &yearRn);
	return;
}

/*****************************************************************************
**  
**  tRunTimer::addMetTime() and getMetTime()
**  
**  Increments MetTime and EtITime using flag
**
*****************************************************************************/
void tRunTimer::addMetTime(int flag)
{
	if (flag == 1)
		MetTime = tstep + (++metStepIndex) * metstep;
	if (flag == 2)
		EtITime = tstep + (++etStepIndex) * etistep;
	return;
}

double tRunTimer::getMetTime(int flag) 
{
	if (flag == 1)
		return MetTime;
	if (flag == 2)
		return EtITime;
	return 0;
}

/*****************************************************************************
**  
**  tRunTimer::isGaugeTime(double dt)
**  
**  Checks to see if it is time for rain gauge data input. 
**
*****************************************************************************/
int tRunTimer::isGaugeTime(double dt)
{
	if (isMultiple(currentTime - tstep, dt))
		return 1;
	else
		return 0;
}

/*****************************************************************************
**  
**  tRunTimer::Start(double start, double end )
**   
**  Sets the current time and run duration.
**
*****************************************************************************/
void tRunTimer::Start( double start, double end ) 
{
	assert( end > start );
	currentTime = start;
	previousStep = 0.0;
	endTime = end;
}

/*****************************************************************************
**  
**  tRunTimer::Advance( double dt )
**   
**  Increments the current time by dt. Returns 1 if there is still time
**  remaining, 0 if the time is up.
**
*****************************************************************************/
int tRunTimer::Advance( double dt ) 
{     
	if (dt != previousStep || modelStep == 0) {
		stepOrigin = currentTime;
		modelStep = 0;
		previousStep = dt;
	}
	currentTime = stepOrigin + (++modelStep) * dt;
	correctCalendarTime(currentTime, dt, &minute, &hour, &day, &month, &year);
	return( currentTime < endTime - kTimeTol );
}

/*****************************************************************************
**  
**  tRunTimer::correctCalendarTime()
**
**  If change of hour occurs, this function updates all other calendar vars
**  NOTE: The function is supposed to be called AFTER generic time 'cTime'
**  has been incremented with a generic time step 'dt'   
**
*****************************************************************************/
void tRunTimer::correctCalendarTime(double cTime, double dt, int *mi, 
									int *hr, int *dy, int *mo, int *yr)
{ 
	// Count the whole-hour boundaries crossed between (cTime - dt) and cTime,
	// with a tolerance so that accumulated floating-point error cannot make
	// the calendar skip an hour (previously exact tests on the fractional
	// hour froze the calendar for e.g. 5-minute time steps).
	const double eps = kTimeTol;
	long hNow  = (long)floor(cTime + eps);
	long hPrev = (long)floor(cTime - dt + eps);
	int cntHrs = (int)(hNow - hPrev);
	if (cntHrs < 0) cntHrs = 0;
	double frac = cTime - (double)hNow;   // in [-eps, 1)
	int mins = (int)floor(frac*60.0 + 1.0e-4);
	if (mins < 0) mins = 0;
	if (mins > 59) mins = 59;
	(*mi) = mins;
	
	// Adjust calendar time for required # of hours
	for (int i = 0; i < cntHrs; i++) {
		
		// Increment hours
		(*hr)++;
		
		if ((*hr) == 24) {
			(*dy)++; 
			(*hr) = 0;
		}
		
		if ((*mo) == 2 && (*dy) > days[(*mo)]) { // February
			if ((*hr) == 0) {
				if ( ((*yr)%4) != 0 || ((*dy) > 29)) {
					(*mo)++; // After/Instead February 29th
					(*dy) = 1;
				}
			}
		}
		else if ((*dy) > days[(*mo)]) {
			(*mo)++;
			(*dy) = 1;
			if ((*mo) > 12) {
				(*yr)++;
				(*mo) = 1;
			}
		}
	}
	return;
}

/*****************************************************************************
**  
**  tRunTimer::CheckOutputTime()
**   
**  Checks to see whether it's time to write output yet.
**
*****************************************************************************/
int tRunTimer::CheckOutputTime() 
{	
	if ( currentTime >= nextOutputTime - kTimeTol ) {
		nextOutputTime += outputInterval;
		return 1;
	}
	else return 0;
}

/*****************************************************************************
**  
**  tRunTimer::CheckSpatialOutputTime()
**   
**  Checks to see whether it's time to write output yet.
**
*****************************************************************************/
int tRunTimer::CheckSpatialOutputTime() 
{	
	if ( currentTime >= nextSPOutputTime - kTimeTol ) {
		nextSPOutputTime += SPOutputInterval;
		return 1;
	}
	else return 0;
}

/*****************************************************************************
**  
**  tRunTimer::IsFinished()
**   
**  Checks to see whether the run is finished.
**
*****************************************************************************/
int tRunTimer::IsFinished() 
{	
	return( currentTime >= endTime - kTimeTol );
}

//=========================================================================
//
//
//                  Section 3: tRunTimer Get/Set Functions
//
//
//=========================================================================
double tRunTimer::RemainingTime(double t) { 
	return (endTime - t); }

double tRunTimer::getOutputIntervalSec() {
	return outputInterval*3600.0; }

double tRunTimer::getSpatialOutputIntervalSec() {
	return SPOutputInterval*3600.0; }

int tRunTimer::getElapsedSteps(double timeelapsed) {  
	return (int)( timeelapsed/tstep + kTimeTol/tstep ); }  

int tRunTimer::getElapsedETISteps(double timeelapsed) {  
	return (int)( timeelapsed/etistep + kTimeTol/etistep ); }  

int tRunTimer::getElapsedMETSteps(double timeelapsed) {  
	return (int)( timeelapsed/metstep + kTimeTol/metstep ); }  

int tRunTimer::getResStep(double time) {
	return ( (int)floor((time+currentTime)/outputInterval) ); }  

double tRunTimer::get_abs_hour(double t) {
	return (currentTime+t); }

int tRunTimer::getStepForSpecifiedDT(double time, double dtrf) {
	return ( (int)ceil(time/dtrf - kTimeTol/dtrf) ); } 

//=========================================================================
//
//
//                  Section 4: tRunTimer TimeStep Functions
//
//
//=========================================================================

/*****************************************************************************
**  
**  tRunTimer::res_time_mid(step, ihour, imin)
**   
**  Compute the time (hours, minutes) corresponding to the center of a 
**  time step. 
**
**  Algorithm:
**    obtain absolute hour of center of time step
**    get hours and minutes
**
*****************************************************************************/
void tRunTimer::res_time_mid(int step, int *ihour, int *imin) 
{ 
	double t_hour=((double)step+.5)*outputInterval + startHour;
	*ihour = (int)t_hour;
	*imin  = (int)((t_hour-(double)(*ihour))*60.+.5);
	return;
}

double tRunTimer::res_hour_mid(int it) 
{
	return startHour + ((double)it+.5)*outputInterval;
}

/*****************************************************************************
**  
**  tRunTimer::res_time_begin(step,ihour,imin)
**             res_hour_begin(int it)
**
**  Compute the time (hours, minutes) corresponding to the beginning of a 
**  time step. 
**
**  Algorithm:
**    obtain absolute hour of center of time step
**    get hours and minutes
**
*****************************************************************************/
void tRunTimer::res_time_begin(int step, int *ihour, int *imin) 
{
	double t_hour=(double)step*outputInterval + startHour;
	*ihour=(int)t_hour;
	*imin=(int)((t_hour-(double)(*ihour))*60.+.5);
	return;
}

double tRunTimer::res_hour_begin(int it) 
{
	return startHour + (double)it*outputInterval;
}

/*****************************************************************************
**  
**  tRunTimer::res_time_end(step,ihour,imin)
**   
**  Compute the time (hours, minutes) corresponding to the end of a 
**  time step. 
**
**  Algorithm:
**    obtain absolute hour of center of time step
**    get hours and minutes
**
*****************************************************************************/
void tRunTimer::res_time_end(int step, int *ihour, int *imin) 
{
	double t_hour=((double)step+1.0)*outputInterval + startHour;
	*ihour=(int)t_hour;
	*imin=(int)((t_hour-(double)(*ihour))*60.+.5);
	return;
}

double tRunTimer::res_hour_end(int it) 
{
	return startHour + (double)(it+1)*outputInterval;
}


//=========================================================================
//
//
//                          End of tRunTimer.cpp
//
//
//=========================================================================
