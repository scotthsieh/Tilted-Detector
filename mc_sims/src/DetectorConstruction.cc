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
/// \file B1/src/DetectorConstruction.cc
/// \brief Implementation of the B1::DetectorConstruction class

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
#include "GlobalEnergyScott.hh"
using namespace std;

extern float reflectorZ;
extern float reflectorMolarMass;
extern float reflectorDensity;
extern float pixelPitch;
extern int detectorStyleSetting;

namespace B1
{


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  GlobalCounterInit();
  // Get nist material manager
  G4NistManager* nist = G4NistManager::Instance();

  // Envelope parameters
  //

  // Make materials -- some of these definitions are now extraneous

  G4Element* elSi = new G4Element("Silicon",
                                  "Si",
                                  14.0, 28.1 * g/mole );

    G4int numberofElements;

    // Air
    G4Material* fSi = new G4Material( "ScottSilicon",
                          2.33*g/cm3,
                          numberofElements = 1);
    fSi->AddElement(elSi, 1.0);

  G4Element* elW = new G4Element("Tungsten",
                                  "W",
                                  74.0, 183.84 * g/mole );

    G4Material* fW = new G4Material( "ScottTungsten",
                          19.3*g/cm3,
                          numberofElements = 1);
    fW->AddElement(elW, 1.0);

    // hypothetical for debugging
    G4Material* fUnW = new G4Material( "UnTungsten",
                          1930*g/cm3,
                          numberofElements = 1);
    fUnW->AddElement(elW, 1.0);


  G4Element* elCe = new G4Element("Cerium",
                                  "Ce",
                                  58.0, 140.1 * g/mole );

    G4Material* fCe = new G4Material( "ScottCerium",
                          //19.3 * g/cm3,
                          6.8*g/cm3,
                          numberofElements = 1);
    fCe->AddElement(elCe, 1.0);

  G4Element* elMo = new G4Element("Moly",
                                  "Mo",
                                  42.0, 95.95 * g/mole );

    G4Material* fMo = new G4Material( "ScottMoly",
                          10.2*g/cm3,
                          numberofElements = 1);
    fMo->AddElement(elMo, 1.0);

  G4Element* elSn = new G4Element("Tin",
                                  "Sn",
                                  50.0, 118.7 * g/mole );

    G4Material* fSn = new G4Material( "ScottTin",
                          7.3*g/cm3,
                          numberofElements = 1);
    fSn->AddElement(elSn, 1.0);

  G4Element* elPb = new G4Element("Lead",
                                  "Pb",
                                  82.0, 207 * g/mole );

  G4Element* elH = new G4Element("Hydrogen", "H",
                                  1.0, 1.01  * g/mole );
  G4Element* elC = new G4Element("Carbon", "C",
                                  6.0, 12.0  * g/mole );
  G4Element* elO = new G4Element("Oxygen", "O",
                                  8.0, 16.0  * g/mole );

  G4Element* elCustom = new G4Element("CommandLine",
                                  "User",
                                  reflectorZ, reflectorMolarMass * g/mole );

    G4double fracMass;
    G4Material* fReflect = new G4Material( "ScottReflector",
                          (1.19 + reflectorDensity) * g/cm3, // PMMA
                          numberofElements = 4);
    fReflect->AddElement(elH, fracMass = 0.080541 * 1.19 / (1.19 + reflectorDensity) * perCent);
    fReflect->AddElement(elC, fracMass = 0.599846 * 1.19 / (1.19 + reflectorDensity) * perCent);
    fReflect->AddElement(elO, fracMass = 0.319613 * 1.19 / (1.19 + reflectorDensity) * perCent);
    fReflect->AddElement(elCustom, fracMass = reflectorDensity / (1.19 + reflectorDensity) * perCent);

  G4Element* elS = new G4Element("Sulfur",
                                  "S",
                                  16.0, 32.1 * g/mole );
  G4Element* elGd = new G4Element("Gad",
                                  "Gd",
                                  64.0, 157.3 * g/mole );

  float packingFraction = 1.0; // it's actually like 99.9%

    G4Material* fGadox = new G4Material( "Gadox",
                          7.3*g/cm3 * packingFraction,
                          numberofElements = 3);
    fGadox->AddElement(elO, fracMass = 0.084527 * perCent);
    fGadox->AddElement(elS, fracMass = 0.084704 * perCent);
    fGadox->AddElement(elGd, fracMass = 0.830769 * perCent);

  G4double env_sizeXY = 20*cm;
  G4double env_sizeZ = 1.5*mm;

  float refWidth = 0;
  if (pixelPitch == 1)
    refWidth = 0.1;
  else if (pixelPitch == 0.75)
    refWidth = 0.08;
  else if (pixelPitch == 0.5)
    refWidth = 0.08;
  else {
    cout << "warning, not a pitch we expect";
    refWidth = 999999; 
    exit(-1);
  }

  G4double halfFoilWidth = refWidth/2 * mm;
  G4double foilShrink = 0 * mm;
  G4Material* foilMat = fReflect;
 
  G4Material* env_mat = fGadox;

// ================

  // Option to switch on/off checking of volumes overlaps
  //
  G4bool checkOverlaps = true;

  //
  // World
  //
  G4double world_sizeXY = 1.2*env_sizeXY;
  G4double world_sizeZ  = 1.2*env_sizeZ;
  G4Material* world_mat = nist->FindOrBuildMaterial("G4_AIR");

  auto solidWorld = new G4Box("World",                           // its name
    0.5 * world_sizeXY, 0.5 * world_sizeXY, 0.5 * world_sizeZ);  // its size

  auto logicWorld = new G4LogicalVolume(solidWorld,  // its solid
    world_mat,                                       // its material
    "World");                                        // its name

  auto physWorld = new G4PVPlacement(nullptr,  // no rotation
    G4ThreeVector(),                           // at (0,0,0)
    logicWorld,                                // its logical volume
    "World",                                   // its name
    nullptr,                                   // its mother  volume
    false,                                     // no boolean operation
    0,                                         // copy number
    checkOverlaps);                            // overlaps checking

  //
  // Envelope
  //
  auto solidEnv = new G4Box("Envelope",                    // its name
    0.5 * env_sizeXY, 0.5 * env_sizeXY, 0.5 * env_sizeZ);  // its size

  auto logicEnv = new G4LogicalVolume(solidEnv,  // its solid
    env_mat,                                     // its material
    "Envelope");                                 // its name

  new G4PVPlacement(nullptr,  // no rotation
    G4ThreeVector(),          // at (0,0,0)
    logicEnv,                 // its logical volume
    "Envelope",               // its name
    logicWorld,               // its mother  volume
    false,                    // no boolean operation
    0,                        // copy number
    checkOverlaps);           // overlaps checking

  // FOIL options -- this is now reflective septa, so a bit of misnomer 

  G4ThreeVector pos1 = G4ThreeVector(0, 1*cm, 0*cm);

  G4LogicalVolume* logicFoil;

  float reflector_depth_multiplier = 1;

  if (detectorStyleSetting == 2) {
    //reflector_depth_multiplier = 0.5;
    reflector_depth_multiplier = 1;
  }

    auto solidFoil = new G4Box("Foil",                    // its name
      0.5 * env_sizeXY, halfFoilWidth, 0.5 * env_sizeZ * reflector_depth_multiplier);  // non-tilted foil
  //    0.5 * env_sizeXY, halfFoilWidth, 0.5 * env_sizeZ * mm * sqrt(2));  // tilted foils

    logicFoil = new G4LogicalVolume(solidFoil,  // its solid
      foilMat,                                     // its material
      "Reflector");                                 // its name

  G4LogicalVolume* orthoFoil;

    auto solidOrthoFoil = new G4Box("Foil2",                    // its name
      halfFoilWidth, (pixelPitch - 2*halfFoilWidth)/2, 0.5 * env_sizeZ * reflector_depth_multiplier);  // non-tilted foil
  //    0.5 * env_sizeXY, halfFoilWidth, 0.5 * env_sizeZ * mm * sqrt(2));  // tilted foils

    orthoFoil = new G4LogicalVolume(solidOrthoFoil,  // its solid
      foilMat,                                     // its material
      "ReflectorOrtho");                                 // its name

  int copyNo = 1;
    for (int i = -10; i <= 10; i++) {
      if (detectorStyleSetting == 2) {
        // NOTE: this geometry has not been validated, and I never ended up testing it
        // so it may not reflect what was intended in the paper 
        for (int zzOffset = 0; zzOffset <= 1; zzOffset++) {
          new G4PVPlacement( nullptr, 
            G4ThreeVector(0, pixelPitch * i + zzOffset * halfFoilWidth*2, -(0.25 + zzOffset * 0.5) * env_sizeZ),  
            logicFoil,                 // its logical volume
            "foilSet",               // its name
            logicEnv,               // its mother  volume
            false,                    // no boolean operation
            copyNo++,                        // copy number
            checkOverlaps);           // overlaps checking
          for (int j = -10; j <= 10; j++) {
            // these have to be 1mm-ish in Y, must be at integer X
            new G4PVPlacement( nullptr,  // no rotation
              G4ThreeVector(pixelPitch*j + zzOffset * halfFoilWidth*2, pixelPitch * (i+0.5)+ zzOffset * halfFoilWidth*2, 
                -(0.25 + zzOffset * 0.5) * env_sizeZ * mm), // adjust for alignment with 2D-ASG sims? 
              orthoFoil,                 // its logical volume
              "foilSet",               // its name
              logicEnv,               // its mother  volume
              false,                    // no boolean operation
              copyNo++,                        // copy number
              checkOverlaps);           // overlaps checking
          }
        }
      }
      else {
        // create a series of 21x21 reflective foils (so enough for a 10x10 pixel array)
        // these are long in X, spaced every pixelPitch at integer Y.
        new G4PVPlacement( nullptr, 
          G4ThreeVector(0, pixelPitch * i, 0),  
          logicFoil,                 // its logical volume
          "foilSet",               // its name
          logicEnv,               // its mother  volume
          false,                    // no boolean operation
          copyNo++,                        // copy number
          checkOverlaps);           // overlaps checking
        for (int j = -10; j <= 10; j++) {
          // these have to be 1mm-ish in Y, must be at integer X
          new G4PVPlacement( nullptr,  // no rotation
            G4ThreeVector(pixelPitch*j, pixelPitch * (i+0.5), 0), 
            orthoFoil,                 // its logical volume
            "foilSet",               // its name
            logicEnv,               // its mother  volume
            false,                    // no boolean operation
            copyNo++,                        // copy number
            checkOverlaps);           // overlaps checking
        }
      }
    }
  

  //
  // Shape 1
  //
  /*
  G4Material* shape1_mat = nist->FindOrBuildMaterial("G4_A-150_TISSUE");
  G4ThreeVector pos1 = G4ThreeVector(0, 2*cm, -7*cm);

  // Conical section shape
  G4double shape1_rmina =  0.*cm, shape1_rmaxa = 2.*cm;
  G4double shape1_rminb =  0.*cm, shape1_rmaxb = 4.*cm;
  G4double shape1_hz = 3.*cm;
  G4double shape1_phimin = 0.*deg, shape1_phimax = 360.*deg;
  auto solidShape1 = new G4Cons("Shape1", shape1_rmina, shape1_rmaxa, shape1_rminb, shape1_rmaxb,
    shape1_hz, shape1_phimin, shape1_phimax);

  auto logicShape1 = new G4LogicalVolume(solidShape1,  // its solid
    shape1_mat,                                        // its material
    "Shape1");                                         // its name

  new G4PVPlacement(nullptr,  // no rotation
    pos1,                     // at position
    logicShape1,              // its logical volume
    "Shape1",                 // its name
    logicEnv,                 // its mother  volume
    false,                    // no boolean operation
    0,                        // copy number
    checkOverlaps);           // overlaps checking

  //
  // Shape 2
  //
  G4Material* shape2_mat = nist->FindOrBuildMaterial("G4_BONE_COMPACT_ICRU");
  G4ThreeVector pos2 = G4ThreeVector(0, -1*cm, 7*cm);

  // Trapezoid shape
  G4double shape2_dxa = 12*cm, shape2_dxb = 12*cm;
  G4double shape2_dya = 10*cm, shape2_dyb = 16*cm;
  G4double shape2_dz  = 6*cm;
  auto solidShape2 = new G4Trd("Shape2",  // its name
    0.5 * shape2_dxa, 0.5 * shape2_dxb, 0.5 * shape2_dya, 0.5 * shape2_dyb,
    0.5 * shape2_dz);  // its size

  auto logicShape2 = new G4LogicalVolume(solidShape2,  // its solid
    shape2_mat,                                        // its material
    "Shape2");                                         // its name

  new G4PVPlacement(nullptr,  // no rotation
    pos2,                     // at position
    logicShape2,              // its logical volume
    "Shape2",                 // its name
    logicEnv,                 // its mother  volume
    false,                    // no boolean operation
    0,                        // copy number
    checkOverlaps);           // overlaps checking

  // Set Shape2 as scoring volume
  //
  */

  //
  //always return the physical World
  //
  
  //fScoringVolume = logicFoil;
  fScoringVolume = logicEnv; // the 'envelope' is the scintillator


  return physWorld;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

}
