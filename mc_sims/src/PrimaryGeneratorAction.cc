//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
//
/// \file B1/src/PrimaryGeneratorAction.cc
/// \brief Implementation of the B1::PrimaryGeneratorAction class

#include "PrimaryGeneratorAction.hh"

#include "G4LogicalVolumeStore.hh"
#include "G4LogicalVolume.hh"
#include "G4Box.hh"
#include "G4RunManager.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include <fstream>
using namespace std;

extern int rerollSetting;
extern float pixelPitch;

extern float sourceX;
extern float sourceY;

extern G4String outputEnergyFilename;

const double scan_step = 0.05;
const double scan_min = -0.975;

const int scan_grid_max = 60;

/*
const double scan_step = 0.05;
const double scan_min = -0.475;*/




// self-deprecating variable names because they shouldn't be global


namespace B1
{

void GlobalCounterReset();

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

PrimaryGeneratorAction::PrimaryGeneratorAction()
{
  // hardcoded stuff
  scan_dest_x = -1; // this makes it "start" at 0 on first iteration
  scan_dest_y = 0;

  G4int n_particle = 1;
  fParticleGun  = new G4ParticleGun(n_particle);

  // default particle kinematic
  G4ParticleTable* particleTable = G4ParticleTable::GetParticleTable();
  G4String particleName;
  G4ParticleDefinition* particle
    = particleTable->FindParticle(particleName="gamma");
  fParticleGun->SetParticleDefinition(particle);
  fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0.,0.,1.));
  fParticleGun->SetParticleEnergy(6.*MeV);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
  delete fParticleGun;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent)
{
  //this function is called at the begining of ecah event
  //

  // In order to avoid dependence of PrimaryGeneratorAction
  // on DetectorConstruction class we get Envelope volume
  // from G4LogicalVolumeStore.

  G4double envSizeXY = 0;
  G4double envSizeZ = 0;

  if (!fEnvelopeBox)
  {
    G4LogicalVolume* envLV
      = G4LogicalVolumeStore::GetInstance()->GetVolume("Envelope");
    if ( envLV ) fEnvelopeBox = dynamic_cast<G4Box*>(envLV->GetSolid());
  }

  if ( fEnvelopeBox ) {
    envSizeXY = fEnvelopeBox->GetXHalfLength()*2.;
    envSizeZ = fEnvelopeBox->GetZHalfLength()*2.;
  }
  else  {
    G4ExceptionDescription msg;
    msg << "Envelope volume of box shape not found.\n";
    msg << "Perhaps you have changed geometry.\n";
    msg << "The gun will be place at the center.";
    G4Exception("PrimaryGeneratorAction::GeneratePrimaries()",
     "MyCode0002",JustWarning,msg);
  }

  bool reroll = true;


  // select the target location
  G4double x0 = 0;
  G4double y0 = 0; 
  G4double z0 = -100 * cm;

  G4double rangeMax = 5*mm; // hit a square with this side length
  
  while (reroll) {
    x0 = rangeMax*(G4UniformRand()-0.5);
    y0 = rangeMax*(G4UniformRand()-0.5);

    if (rerollSetting == 0) // no ASG
      reroll = false;
    else if (rerollSetting == 1) { // 1D every 1 mm, assume 0.15 mm
      // NOTE - these ASG settings were not used in the final paper; instead, events were censored in the matlab analysis code
      float X = x0 / mm;
      reroll = !( (X - std::floor(X)) > 0.075 && (X - std::floor(X)) < 0.925 );
    }
    else if (rerollSetting == 2) { // 2D every 0.5 mm
      float X = 2 * x0 / mm;
      bool rerollOne =  !( (X - std::floor(X)) > 0.1 && (X - std::floor(X)) < 0.9 );
      X = 2 * y0 / mm;
      bool rerollTwo =  !( (X - std::floor(X)) > 0.1 && (X - std::floor(X)) < 0.9 );
      reroll = (rerollOne || rerollTwo);
    }
    else if (rerollSetting == 3) {
      // raster scan code
      scan_dest_x++;
      if (scan_dest_x >= scan_grid_max) {
        scan_dest_x = 0;
        scan_dest_y ++;
        if (scan_dest_y >= scan_grid_max) {
          scan_dest_y = 0;
        }
      }
      x0 = scan_dest_x * scan_step + scan_min;
      y0 = scan_dest_y * scan_step + scan_min;
      reroll = false;
    }
    else {
      reroll = true;
      G4cout << "reroll setting is wrongly defined" << G4endl;
    }
  }

  // gun always starts at same location
  G4ThreeVector sourcePos = G4ThreeVector(sourceX*mm,sourceY*mm,100*cm);
  fParticleGun->SetParticlePosition(sourcePos);

  G4ThreeVector targetPos = G4ThreeVector(x0,y0,0);
  G4ThreeVector dir = targetPos - sourcePos;
  dir.setMag(1);

  fParticleGun->SetParticleMomentumDirection(dir);

  fParticleGun->GeneratePrimaryVertex(anEvent);

  ofstream outfile;
  outfile.open(outputEnergyFilename, std::ios_base::app);
  outfile << x0 << " " << y0 << " 0 -9 -1" << std::endl;
  GlobalCounterReset();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

}


