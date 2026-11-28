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
**  tInputFile.cpp: Functions for class tInputFile (see tInputFile.h)
**
***************************************************************************/

#include "src/tInOut/tInputFile.h"
#include "src/Headers/globalIO.h"
#include <cstring>
#include <string>
#include <cstdlib>
#include <cerrno>
#include <limits>
#include <cmath>

//=========================================================================
//
//
//                  Section 1: tInputFile Constructors/Destructors
//
//
//=========================================================================

tInputFile::tInputFile( const char *filename )
{
	strcpy(InFileName, filename);
	infile.open( filename );
	if( !infile.good() ){
		cout << "\n\ntInputFile: Unable to open file '"
		<<InFileName<<"'."<<endl;
		cout << "Exiting Program...\n\n";
		exit(1);
	}
}

tInputFile::~tInputFile()
{
	Cout<<"tInputFile Object has been destroyed..."<<endl<<flush;
} 

void tInputFile::CloseOldAndOpenNew( const char * filename) {
	infile.close();
	strcpy(InFileName, filename); //
	infile.open( filename );
	if( !infile.good() ){
		cout << "\ntInputFile: Unable to open '"<< InFileName << "'." << endl;
		cout << "Exiting Program...\n\n";
		exit(1);
	}
}

//=========================================================================
//
//
//                  Section 2: tInputFile ReadItem Functions
//
//
//=========================================================================


/***************************************************************************
**
**  tInputFile item lookup
**
**  An item is a line whose keyword (the text before ':' or, without a
**  colon, the first whitespace-delimited token) equals itemCode exactly,
**  followed by a line holding the value. Lines of any length are read with
**  std::getline, so an over-long line can no longer put the stream in a
**  failed state that the old fixed-buffer loop never left (endless loop).
**  Lines starting with kCommentMark are skipped. Comparison is exact, so a
**  keyword can no longer match a longer keyword it is a prefix of
**  (e.g. CHANNELWIDTH vs CHANNELWIDTHCOEFF).
**
***************************************************************************/
static std::string tif_trim(const std::string &x)
{
	size_t a = x.find_first_not_of(" \t\r\n");
	if (a == std::string::npos) return "";
	size_t b = x.find_last_not_of(" \t\r\n");
	return x.substr(a, b - a + 1);
}

bool tInputFile::findItem( const char *itemCode, std::string &value )
{
	if ( !infile.is_open() ) {
		cout << "\nFATAL ERROR: Input file '" << InFileName
		     << "' is not open while reading '" << itemCode << "'." << endl;
		exit(1);
	}
	infile.clear();
	infile.seekg( 0, ios::beg );
	std::string line;
	bool found = false;
	while ( std::getline(infile, line) ) {
		std::string t = tif_trim(line);
		if (t.empty() || t[0] == kCommentMark) continue;
		size_t c = t.find(':');
		std::string key = (c == std::string::npos)
			? t.substr(0, t.find_first_of(" \t"))
			: tif_trim(t.substr(0, c));
		if (key == itemCode) {
			found = true;
			if (std::getline(infile, line)) value = tif_trim(line);
			else value.clear();
			break;
		}
	}
	infile.clear();
	infile.seekg( 0, ios::beg );
	if (!found) {
		cout << "\nWarning: parameter '" << itemCode
		     << "' not found in input file '" << InFileName << "'." << endl;
	}
	return found;
}

// A value is "missing" when absent, empty or the placeholder None.
static bool tif_missing(bool found, const std::string &v)
{
	return !found || v.empty() || v == "None" || v == "none" || v == "NONE";
}

static void tif_bad_number(const char *itemCode, const std::string &v, const char *type)
{
	cout << "\nFATAL ERROR: parameter '" << itemCode << "' has value '" << v
	     << "', which is not a valid " << type << "." << endl;
	cout << "Exiting Program...\n\n";
	exit(1);
}

int tInputFile::ReadItem( const int &datType, const char *itemCode )
{
	std::string v;
	bool found = findItem(itemCode, v);
	if (tif_missing(found, v)) return -9999;
	char *endp = nullptr;
	errno = 0;
	long x = strtol(v.c_str(), &endp, 10);
	if (errno == ERANGE || endp == v.c_str() || tif_trim(endp).size() > 0)
		tif_bad_number(itemCode, v, "integer");
	if (x < std::numeric_limits<int>::min() || x > std::numeric_limits<int>::max())
		tif_bad_number(itemCode, v, "representable integer");
	return static_cast<int>(x);
}

long tInputFile::ReadItem( const long &datType, const char *itemCode )
{
	std::string v;
	bool found = findItem(itemCode, v);
	if (tif_missing(found, v)) return -9999;
	char *endp = nullptr;
	errno = 0;
	long x = strtol(v.c_str(), &endp, 10);
	if (errno == ERANGE || endp == v.c_str() || tif_trim(endp).size() > 0)
		tif_bad_number(itemCode, v, "integer");
	return x;
}

double tInputFile::ReadItem( const double &datType, const char *itemCode )
{
	std::string v;
	bool found = findItem(itemCode, v);
	if (tif_missing(found, v)) return -999999.;
	char *endp = nullptr;
	errno = 0;
	double x = strtod(v.c_str(), &endp);
	if (errno == ERANGE || !std::isfinite(x) || endp == v.c_str() || tif_trim(endp).size() > 0)
		tif_bad_number(itemCode, v, "finite number");
	return x;
}

void tInputFile::ReadItem( char * theString, const char *itemCode )
{
	std::string v;
	bool found = findItem(itemCode, v);
	if (!found) {
		strcpy(theString, "-999");
		return;
	}
	if (v.size() >= kMaxNameLength) {
		cout << "\nFATAL ERROR: value of parameter '" << itemCode << "' is "
		     << v.size() << " characters; the maximum is " << kMaxNameLength - 1
		     << "." << endl;
		cout << "Exiting Program...\n\n";
		exit(1);
	}
	strcpy(theString, v.c_str());
}

int tInputFile::IsItemIn( const char *itemCode )
{
	if ( !infile.is_open() ) {
		cout << "\nFATAL ERROR in tInputFile::IsItemIn: input file not open while searching for '"
		     << itemCode << "'." << endl;
		exit(1);
	}
	infile.clear();
	infile.seekg( 0, ios::beg );
	std::string line;
	int found = 0;
	while ( std::getline(infile, line) ) {
		std::string t = tif_trim(line);
		if (t.empty() || t[0] == kCommentMark) continue;
		size_t c = t.find(':');
		std::string key = (c == std::string::npos)
			? t.substr(0, t.find_first_of(" \t"))
			: tif_trim(t.substr(0, c));
		if (key == itemCode) { found = 1; break; }
	}
	infile.clear();
	infile.seekg( 0, ios::beg );
	return found;
}

//=========================================================================
//
//
//                        End of InputFile.cpp
//
//
//=========================================================================
