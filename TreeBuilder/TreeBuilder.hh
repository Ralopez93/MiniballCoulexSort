// TreeBuilder: The main routine that calls GammaTree or TransferTree
// Liam Gaffney (liam.gaffney@cern.ch) - 31/08/2018

#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#ifndef ParticleGammaTree_hh
#include "ParticleGammaTree.hh"
#endif

#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
using namespace std;

// Command line interface
#ifndef __COMMAND_LINE_INTERFACE
#include "CommandLineInterface.hh"
#endif

vector<char *> InputFiles;
string OutputFile;
string CalibrationFile;
bool singles = false;
bool gamgam = false;
bool addback = false;
bool reject = false;
bool segsum = false;
bool crex = false;
bool trex = false;
bool cdpad = false;
bool ionch = false;
bool spede = false;
bool verbose = false;
int cur_run_nbr = -1;
CommandLineInterface *interface = new CommandLineInterface();

void PrintInput();
