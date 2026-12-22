#include <cstdio>
//#include <cstdlib>
//#include <cstring>
//#include <cmath>
#include <list>
//#include <sstream>
//#include <stddef.h>
//#include "wasim.h"
#include "modconst.h"  
//#include "stringp.h"   
#include "modef.h"     
#include "teilmod.h"   
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _MPI
#include <mpi.h>
#endif

using namespace std;

void BalancesClass::ClearMemory()
{
	// releasing all grids for runoff components etc.
	free_matrix(QTOT, gridinfo[qtotindex].nrl, gridinfo[qtotindex].nrh, 1, ncols, nrows); QTOT = NULL;

	if (QTOTgridname) free(QTOTgridname); QTOTgridname = NULL;

	delete_grid(qtotindex);


}

BalancesClass::BalancesClass(int& retvalue, wasim::mystream* Stream, TLastResults* LastResults, int maxLastResults,
	double breitearg, double laengearg, double bezugsmeridianarg, char* bezeichnung,
	char* steuername, int LogLevel, int progaus,
	double p_min_to_int_end, int p_numsubb, int* p_listsubb,
	gridinfotype* p_gridinfo,
	int* p_zarray, statrecord* p_zone, firstlast* p_FirstLastCol,
	int p_zonmax, int p_zonmaxwert,
	int p_ncols, int p_nrows, int p_mpistartrow, int p_mpiendrow,
	double p_xll, double p_yll,
	double p_cellsize, double      p_nodata,
	long mine, long ste, long tge, long mte, long jre, double p_timekorr,
	LUSEtabletype* p_LUtable,
	SOILtabletype* p_SOILtable,
	MultiLayerLUSEType* p_MultiLayerLUTable,
	bool WriteASCIIGrids, bool WriteDoubleGrids, bool WriteNetcdfGrids, char* DefaultInputDirectory, char* DefaultOutputDirectory,
	long* v_mpiregioncnt, std::vector<mpihalo>* p_sendHalo, std::vector<mpihalo>* p_recvHalo,
	int p_doSpinUp, bool p_routingmode, std::vector<HRUMapElement*>* p_vHRU, int substepcnt, bool p_SectionNotFoundRethrow):
teilmodellklasse(Stream, breitearg, laengearg, bezugsmeridianarg, bezeichnung, steuername, LogLevel, progaus, p_min_to_int_end, p_numsubb, p_listsubb,
		p_gridinfo, p_zarray, p_zone, p_FirstLastCol, p_zonmax, p_zonmaxwert,
		p_ncols, p_nrows, p_mpistartrow, p_mpiendrow, p_xll, p_yll, p_cellsize, p_nodata, mine, ste, tge, mte, jre, p_timekorr,
		p_LUtable, p_SOILtable, p_MultiLayerLUTable,
		WriteASCIIGrids, WriteDoubleGrids, WriteNetcdfGrids, DefaultInputDirectory, DefaultOutputDirectory, v_mpiregioncnt, p_sendHalo, p_recvHalo,
		p_doSpinUp, p_routingmode, p_vHRU, substepcnt, p_SectionNotFoundRethrow)
{
	try
	{
		retvalue = 0;

		if (routingmode)
		{
			do_it = 0; // wether the submodels code for do_it is set to 0 or 1: when routingmode is active, this submodel should never run
		}

		if (do_it == 0) return;
		/* reservieren von Speicher fuer die Dateinamen */

#ifdef __TIME__
		(*WSstream) << "file " << __FILE__ << ", compiled at " << __DATE__ << ", " << __TIME__ << "[end-entry]";
		//  (*WSstream) << "file "__FILE__", last modified at "__TIMESTAMP__", compiled at "__DATE__", "__TIME__"\n");
#endif
		if (MPIREG == NULL)
		{
			if (ist_vorhanden(_MPIRegions_))
			{
				MPIREG = gridinfo[getindex(_MPIRegions_)].pointer;
			}
			else
			{
				MPIREG = NULL;
			}
			if (ist_vorhanden(_MPIHelper_))
			{
				MPIHLP = gridinfo[getindex(_MPIHelper_)].pointer;
			}
			else
			{
				MPIHLP = NULL;
			}

		}

		QTOTgridname = newstring(_stringsize_ + 1, 1);

		// reading control file and creating grids that will be used for accumulation of total runoff, evapotranspiration, precipitation and storage change
		fscanfln(steuerdatei, "%s", &(QTOTgridname[0]), "Name of the Total Runoff Grid for ", tstr);
		fscanfln(steuerdatei, "%d", &QTOTwritegrid, "Writegrid QTOT for ", tstr);

		if (ist_vorhanden(_river_exfiltration_)) {
			QBAS = gridinfo[getindex(_river_exfiltration_)].pointer;
		}		
		else		{
			QBAS = NULL;
		}

		if (ist_vorhanden(_Interflow_)) {
			QIFL = gridinfo[getindex(_Interflow_)].pointer;
		}
		else {
			QIFL = NULL;
		}

		if (ist_vorhanden(_Direktabfluss_)) {
			QDIR = gridinfo[getindex(_Direktabfluss_)].pointer;
		}
		else {
			QDIR = NULL;
		}

		if (ist_vorhanden(_melt_from_ice_)) {
			QICE = gridinfo[getindex(_melt_from_ice_)].pointer;
		}
		else {
			QICE = NULL;
		}

		if (ist_vorhanden(_melt_from_firn_)) {
			QFIRN = gridinfo[getindex(_melt_from_firn_)].pointer;
		}
		else {
			QFIRN = NULL;
		}

		if (ist_vorhanden(_SnowMelt_onGlacier_)) {
			QSGL = gridinfo[getindex(_SnowMelt_onGlacier_)].pointer;
		}
		else {
			QSGL = NULL;
		}

		if (ist_vorhanden(_GlacierizedCells_)) {
			ICE = gridinfo[getindex(_GlacierizedCells_)].pointer;
		}
		else {
			ICE = NULL;
		}

		int i = 1;
		while (gridinfo[i].identification != NULL)
		{
			i++;
		}

		QTOT = matrix(mpistartrow, mpiendrow, 1, ncols, nrows);
		initialize_grid(i, QTOTgridname, QTOT, NULL, 0, _total_runoff_, QTOTwritegrid, mpistartrow, mpiendrow);
		for (int k = mpistartrow; k <= mpiendrow; k++)
		{
			for (int j = FirstLastCol[k].First; j <= FirstLastCol[k].Last; j++)
			{
				if ((zn[k][j] != nodata) && (MPIREG[k][j] == mpi_rank))
				{
					QTOT[k][j] = 0;
				}
				else
				{
					QTOT[k][j] = nodata;
				}
			}
		}
		qtotindex = i;
		i++;

		if (fclose(steuerdatei) == EOF)
		{
			(*WSstream) << "FATAL: error closing " << steuerdateiname << "[end-entry]";
			throw(11);
		}

	}
	catch(int ex)
	{
		retvalue = ex;
	}
	catch (...)
	{
		retvalue = 1701;
	}
}

//	~BalancesClass ();
void BalancesClass::run(long me, long se, long tg, long mt, long jr)
{
	// when in SpinUp mode, skip balancing
	if (doSpinUp != 0) 
	{
		return;
	}

	if (do_it == 0) return;
	
	double icevalue=0;

	minute = me;
	stunde = (int)(se + timekorr);
	tag = tg;
	monat = mt;
	jahr = jr;

	teilmodellklasse::run(me, se, tg, mt, jr, (char*)_balances_, NULL);

	for (int i = mpistartrow; i <= mpiendrow; i++)
	{
		for (int j = FirstLastCol[i].First; j <= FirstLastCol[i].Last; j++) /* Spalten des Grids */
		{
			if ((zn[i][j] != nodata) && (MPIREG[i][j] == mpi_rank))
			{
				double icevalue = ICE ? ICE[i][j] : 0; // valid range of icevalue now between 0...2
				if (icevalue > 1.0) icevalue = 1.0; // this is for compatibility with the old ice grid containing 1 for ice and 2 for firn. This sequence should still work for both versions. valid range now 0...1
				else if (icevalue < 0.0) icevalue = 0.0; // also for compatibility: the old ice grid contianed -9999 for non-iced cells

				// QTOT[i][j] was already assigned a value in unsatzonmodel (because in case of sub steps, the sub steps results would have been lost)
				// So, DO NOT ADD UNSTAZON RUNOFF COMPONENTS HERE LIKE THIS:
				// if (QBAS) QTOT[i][j]  += (QBAS[i][j]  * (1.0 - icevalue));
				// if (QIFL) QTOT[i][j]  += (QIFL[i][j]  * (1.0 - icevalue));
				// if (QDIR) QTOT[i][j]  += (QDIR[i][j]  * (1.0 - icevalue));
				// Glacier runoff has no sub steps, so the values are valid for the entire time step.
				if (QICE) QTOT[i][j]  += (QICE[i][j]  * icevalue);
				if (QFIRN) QTOT[i][j] += (QFIRN[i][j] * icevalue);
				if (QSGL) QTOT[i][j]  += (QSGL[i][j]  * icevalue);
			}
		}
	}
	// call write method. If configured as monthly sum or so, it will write our the total runoff per grid cell as sum per month
	writegridtofile(qtotindex);

	// setting QTOT to 0, so in unsatzonmodel values can be added again starting from 0 (for sub time steps)
	for (int i = mpistartrow; i <= mpiendrow; i++)
	{
		for (int j = FirstLastCol[i].First; j <= FirstLastCol[i].Last; j++) /* Spalten des Grids */
		{
			if ((zn[i][j] != nodata) && (MPIREG[i][j] == mpi_rank))
			{
				QTOT[i][j] = 0;
			}
		}
	}
}

