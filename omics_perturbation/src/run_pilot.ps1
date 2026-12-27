param(
    [string]$ProjectRoot = 'G:\DeeCamp_omics_perturbation_pilot',
    [string]$PythonExe = 'python'
)

$ErrorActionPreference = 'Stop'
& $PythonExe "$ProjectRoot\src\pilot_validate.py" $ProjectRoot
if ($LASTEXITCODE -ne 0) {
    throw "Pilot validation failed with exit code $LASTEXITCODE"
}
Get-Content -Raw "$ProjectRoot\reports\data_chain_readiness.json"
