#include "DetectorConstruction.hh"

#include "G4RunManager.hh"
#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4Cons.hh"
#include "G4Orb.hh"
#include "G4Sphere.hh"
#include "G4Trd.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include <fstream>
#include <algorithm>
#include <map>
#include <vector>
using namespace std;

extern G4String outputEnergyFilename;

namespace B1
{

// ------- CHANGES BY SCOTT
// this is a "bad" use of global functions but whatever
// stores energies by xy coordinate, identifies and dumps multiplicity

map<vector<int>, float> energyRecord;
vector<int> multiplicity;
map<int, int> xCount;
map<int, int> yCount;
const float MIN_E = 30; // keV
const float PIXEL_SIZE_MM = 0.5;

float totalsEnergy = 0;
float totalsEnergySq = 0;
float accumE = 0;
int integratingDetects = 0;

// --- for tiltfom, I'm tacking on some add'l behavior, and I'm not deleting old code
// which would be proper for a more serious project
vector<int> depositedHistogram;
// -- however, the actual FOM we want is already reported as energy-integrating FOM.

//ofstream logWrite;
//ofstream logAll;

void GlobalCounterInit() {
    multiplicity = vector<int>(100,0);
    depositedHistogram = vector<int>(150,0); // all possible energies
    //logWrite.open("energyLog.txt");
    //logAll.open(outputEnergyFilename);
}
void GlobalCounterReport() {
  G4cout << "Multiplicities for " << MIN_E << " keV minimum: " << G4endl;
  for (int i = 0; i < 6; i++)
    G4cout << "\t" << i << " depositions: " << multiplicity[i] << G4endl;
  
  float totalCounts = 0;
  for (int i : multiplicity)
    totalCounts += i;

  float eN = 0; float eN2 = 0;
  for (int i = 0; i < 100; i++) {
    eN += (1.0f * multiplicity[i]) * (i) / totalCounts;
    eN2 += (1.0f*multiplicity[i]) * pow(i, 2) / totalCounts;
  }

  G4cout << ":: total FOM is: " << (eN * eN) / eN2 << G4endl;

  G4cout << " # of integrating detects is: " << integratingDetects << G4endl;

  G4cout << "Value for E[X] and Var[X] for x, y:" << G4endl;
  for (int dir = 0; dir < 2; dir++) {
    map<int, int> tt;
    if (dir == 0)
        tt = xCount;
    else
        tt = yCount;
    float ex = 0;
    float exSq = 0;
    float totals = 0;
    for (auto xx : tt) {
        ex += xx.first * xx.second;
        exSq += xx.first * xx.first * xx.second;
        totals += xx.second;
        //G4cout << "  " << xx.first << ": " << xx.second;
  }
    G4cout << G4endl << ex / totals << ", " << exSq/totals - pow(ex/totals, 2) << G4endl;

  G4cout << " ============= " << G4endl;
  G4cout << "Energy integrating FOM assuming 1k events: " << pow(totalsEnergy/1000,2) / (totalsEnergySq/1000) << G4endl;
  }
}

void GlobalCounterReset() {
  // integrate and add to multiplicity
  int nEntries = 0;
  float allPixels = 0;
  for (auto er : energyRecord) {
    allPixels += er.second;
    if (er.second > MIN_E) {
      nEntries++; 
      int x = er.first[0];
      int y = er.first[1];
      xCount[x]++;
      yCount[y]++;
    }
  }

  if (allPixels > MIN_E)
    integratingDetects++;

  if (nEntries < multiplicity.size())
      multiplicity[nEntries]++;
  energyRecord.clear();

  depositedHistogram[floor(allPixels)]++;
  totalsEnergy += accumE;
  totalsEnergySq += accumE*accumE;
  //logWrite << accumE << endl;
  //logAll << "0 0 0 -1" << endl;
  accumE = 0;
}

void GlobalCounterInsert(float x, float y, float z, float E) {
  int xIndex = x / PIXEL_SIZE_MM;
  int yIndex = y / PIXEL_SIZE_MM;
  vector<int> indices = {xIndex, yIndex};
  if (energyRecord.count(indices) == 1) {
    energyRecord[indices] += E;
  }
  else {
    energyRecord.insert({indices, E});
  }

  //logAll << x << " " << y << " " << z << " " << E << std::endl;
  // figure out if we're at boundaries -- ugly code to get us from [0,1] 
  // not sure if floor is always less or rounds to zero so whatever
  x -= floor(x);
  y -= floor(y);
  if (x > 0.05 && x < 0.95 && y > 0.05 && y < 0.95)
    accumE += E;
}

}

