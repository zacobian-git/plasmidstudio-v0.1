; The Windows installer. tools/build_release.py runs it:
;   ISCC /DAppVersion=1.0.0 packaging\installer.iss
#ifndef AppVersion
  #error Pass /DAppVersion=x.y.z
#endif

[Setup]
; Never change AppId: it is how an upgrade finds the copy it replaces.
AppId={{8E0B0C52-6E0B-4B5C-9C0A-3E1B7C5D41A7}
AppName=PlasmidStudio
AppVersion={#AppVersion}
AppVerName=PlasmidStudio {#AppVersion}
AppPublisher=PlasmidStudio
AppPublisherURL=https://github.com/zacobian-git/plasmidstudio-v0.1
VersionInfoVersion={#AppVersion}
DefaultDirName={autopf}\PlasmidStudio
DefaultGroupName=PlasmidStudio
DisableProgramGroupPage=yes
; For this user alone unless they ask otherwise: a lab PC's user often
; has no administrator password.
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion=10.0.17763
LicenseFile=..\LICENSE
InfoBeforeFile=..\NOTICE.txt
SetupIconFile=icon.ico
UninstallDisplayIcon={app}\PlasmidStudio.exe
OutputDir=..\release
OutputBaseFilename=PlasmidStudio-{#AppVersion}-windows-setup
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
ChangesAssociations=yes
; The program holds this while it runs, so that setup asks for it to be
; closed rather than closing it over somebody's unsaved edits.
AppMutex=PlasmidStudioRunning
CloseApplications=no

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[InstallDelete]
; An upgrade must not leave the last version's modules behind.
Type: filesandordirs; Name: "{app}\_internal"

[Files]
Source: "..\dist\PlasmidStudio\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{autoprograms}\PlasmidStudio"; Filename: "{app}\PlasmidStudio.exe"
Name: "{autodesktop}\PlasmidStudio"; Filename: "{app}\PlasmidStudio.exe"; Tasks: desktopicon

[Registry]
; Offered in "Open with" for each type, never taken from the program that
; has it now: whatever already opens .dna files keeps opening them.
Root: HKA; Subkey: "Software\Classes\PlasmidStudio.Sequence"; ValueType: string; ValueData: "Sequence file"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\PlasmidStudio.Sequence\DefaultIcon"; ValueType: string; ValueData: "{app}\PlasmidStudio.exe,0"
Root: HKA; Subkey: "Software\Classes\PlasmidStudio.Sequence\shell\open\command"; ValueType: string; ValueData: """{app}\PlasmidStudio.exe"" ""%1"""
#define Offer(Ext) \
  "Root: HKA; Subkey: ""Software\Classes\" + Ext + "\OpenWithProgids""; ValueType: string; ValueName: ""PlasmidStudio.Sequence""; ValueData: """"; Flags: uninsdeletevalue"
#emit Offer(".dna")
#emit Offer(".gb")
#emit Offer(".gbk")
#emit Offer(".genbank")
#emit Offer(".fa")
#emit Offer(".fas")
#emit Offer(".fasta")
#emit Offer(".fna")

[Run]
Filename: "{app}\PlasmidStudio.exe"; Description: "{cm:LaunchProgram,PlasmidStudio}"; Flags: nowait postinstall skipifsilent
