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
/// \file tiltfom.cc
/// \brief Main program, based off the tutorial B1 example.

#include "DetectorConstruction.hh"
#include "ActionInitialization.hh"

#include "G4RunManagerFactory.hh"
#include "G4SteppingVerbose.hh"
#include "G4UImanager.hh"
#include "QBBC.hh"
#include "Shielding.hh"
#include "G4EmPenelopePhysics.hh"

#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"

#include <G4EmStandardPhysics_option3.hh>

#include "Randomize.hh"


#include <chrono>
#include <ctime>
#include <iomanip>

using namespace B1;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

// ugly global variables because I couldn't get the registration codes to work
// many of these are forked from an earlier project and will be set to innocuous values
extern float reflectorZ;
extern float reflectorMolarMass;
extern float reflectorDensity;
extern G4String outputEnergyFilename;
extern float pixelPitch;
extern int rerollSetting;
extern int detectorStyleSetting;

extern float sourceX;
extern float sourceY;

float reflectorZ = -1;
float reflectorMolarMass = 0;
float reflectorDensity = 0;
int detectorStyleSetting = 0;
float sourceX = 0;
float sourceY = 0;

G4String outputEnergyFilename = "energyAll.txt";
float pixelPitch = 1;
int rerollSetting = 0;

int main(int argc,char** argv)
{
  // Detect interactive mode (if no arguments) and define UI session
  //
  G4UIExecutive* ui = nullptr;
//  if ( argc == 1 ) { ui = new G4UIExecutive(argc, argv); }

  if ( argc == 1 ) { 
    G4cout << "Tilt FOM generation. To use, call with the following parameters:" << G4endl;
    G4cout << "  -- macro name: e.g., macro_120.mac for 10k events of the 120 kVp spectrum" << G4endl;
    G4cout << "  -- detector mode: integer 0, 1, or 2 depending on desired construction [see code]" << G4endl;
    G4cout << "  -- x, y: float offset in mm for photon start location" << G4endl;
    G4cout << "  -- ASG mode: integer 0, 1, or 2 that describes how the ASG is structured" << G4endl;
    G4cout << "  -- output file name" << G4endl;

    /* OLD PARAMETER LIST after macros
    G4cout << "  -- reflectorZ: e.g., 64 for Gd" << G4endl;
    G4cout << "  -- reflector AMU: e.g., 157 for Gd" << G4endl;
    G4cout << "  -- added density: e.g., 1 for extra +1 g/cc [on top of PMMA backing, kept fixed]" << G4endl;
    G4cout << "  -- pixel pitch, e.g. 1 for 1 mm" << G4endl;
    G4cout << "  -- reroll behavior, 0 for standard, 1 for inside pixel only, 2 for borders only. only tested for 1 mm! 101/102 are special for 1D/2D ASG in revision, for 0.5 mm pitch only." << G4endl;
    G4cout << "  -- file output for energy dump, e.g. gd_1.txt" << G4endl;
    G4cout << "  -- special mode flag for paper revisions [empty or 0 for no changes, 40 or 63 for packing fractions" << G4endl;
    */

    return 0;
  }
// run as: ./prog_name [macro.mac] [Z] [molarMass] [density]
  if (argc == 7) {

    detectorStyleSetting = atoi(argv[2]);
    sourceX = atof(argv[3]);
    sourceY = atof(argv[4]);
    rerollSetting = atoi(argv[5]);
    outputEnergyFilename = argv[6];

    if (detectorStyleSetting == 0)
      pixelPitch = 1.0;
    else if (detectorStyleSetting == 9)
      pixelPitch = 0.75; 
    else
      pixelPitch = 0.5;


    // add the equivalent of titanium into the reflector
    reflectorZ = 22.0;
    reflectorMolarMass = 47.8;
    reflectorDensity = 0.31;


    // clear the file and write date/time on the top 
    auto now = std::chrono::system_clock::now();
    std::time_t now_time = std::chrono::system_clock::to_time_t(now);
    std::ofstream file(outputEnergyFilename); // default: truncates (overwrites)
    file << "Run started at: " 
         << std::put_time(std::localtime(&now_time), "%Y-%m-%d %H:%M:%S")
         << "\n";
  }
  else {
    G4cout << "incorrect num of arguments" << G4endl;
    return 0;

  }

  // Optionally: choose a different Random engine...
  // G4Random::setTheEngine(new CLHEP::MTwistEngine);

  G4Random::setTheEngine(new CLHEP::MTwistEngine); 
  G4Random::setTheSeed(time(NULL));


  //use G4SteppingVerboseWithUnits
  G4int precision = 4;
  G4SteppingVerbose::UseBestUnit(precision);

  // Construct the default run manager
  //
  auto* runManager =
    G4RunManagerFactory::CreateRunManager(G4RunManagerType::Default);

  // Set mandatory initialization classes
  //
  // Detector construction
  runManager->SetUserInitialization(new DetectorConstruction());

  // Physics list
  // TODO - look at DICOM example and replace that physicsList if needed
  /*G4VModularPhysicsList* physicsList = new QBBC;
  physicsList->SetVerboseLevel(1);
  runManager->SetUserInitialization(physicsList); */

    G4VModularPhysicsList* phys = new Shielding();
    phys->RegisterPhysics( new G4EmPenelopePhysics() ); // does it really work like this
    phys->SetDefaultCutValue(0.1*CLHEP::mm);
    runManager->SetUserInitialization(phys);
  //G4VModularPhysicsList* physicsList = new G4EmStandardPhysics_option3();
  //runManager->SetUserInitialization(new G4EmStandardPhysics_option3);

  // User action initialization
  runManager->SetUserInitialization(new ActionInitialization());

  // Initialize visualization
  //
  G4VisManager* visManager = new G4VisExecutive;
  // G4VisExecutive can take a verbosity argument - see /vis/verbose guidance.
  // G4VisManager* visManager = new G4VisExecutive("Quiet");
  visManager->Initialize();

  // Get the pointer to the User Interface manager
  G4UImanager* UImanager = G4UImanager::GetUIpointer();

  // Process macro or start UI session
  //
  if ( ! ui ) {
    // batch mode
    G4String command = "/control/execute ";
    G4String fileName = argv[1];
    UImanager->ApplyCommand(command+fileName);
  }
  else {
    // interactive mode
    UImanager->ApplyCommand("/control/execute init_vis.mac");
    ui->SessionStart();
    delete ui;
  }

  // Job termination
  // Free the store: user actions, physics_list and detector_description are
  // owned and deleted by the run manager, so they should not be deleted
  // in the main() program !

  delete visManager;
  delete runManager;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo.....
