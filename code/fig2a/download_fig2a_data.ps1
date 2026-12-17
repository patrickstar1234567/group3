param(
    [string]$DataDir = "..\..\data\fig2a"
)

$ErrorActionPreference = "Stop"
$DataDir = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot $DataDir))

$baseChip = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5956nnn"
$baseRNA = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5956nnn"
$chipFiles = @(
    "GSM5956436/suppl/GSM5956436_Ras13_CTCF_q30_x180_norm_seq_depth-dm6.wig.gz",
    "GSM5956442/suppl/GSM5956442_Ras14_CTCF_q30_x180_norm_seq_depth-dm6.wig.gz",
    "GSM5956439/suppl/GSM5956439_Ras13_Cp190_q30_x180_norm_seq_depth-dm6.wig.gz",
    "GSM5956445/suppl/GSM5956445_Ras14_Cp190_q30_x180_norm_seq_depth-dm6.wig.gz"
)
$rnaFiles = @(
    "GSM5956408/suppl/GSM5956408_Ras3_rep1_str1_dm6.bed.gz",
    "GSM5956408/suppl/GSM5956408_Ras3_rep1_str2_dm6.bed.gz",
    "GSM5956409/suppl/GSM5956409_Ras3_rep2_str1_dm6.bed.gz",
    "GSM5956409/suppl/GSM5956409_Ras3_rep2_str2_dm6.bed.gz"
)

New-Item -ItemType Directory -Force -Path $DataDir | Out-Null

foreach ($relative in $chipFiles) {
    $name = Split-Path $relative -Leaf
    $destination = Join-Path $DataDir $name
    if (-not (Test-Path $destination)) {
        curl.exe -L --fail --retry 3 --output $destination "$baseChip/$relative"
    }
}

foreach ($relative in $rnaFiles) {
    $name = Split-Path $relative -Leaf
    $destination = Join-Path $DataDir $name
    if (-not (Test-Path $destination)) {
        curl.exe -L --fail --retry 3 --output $destination "$baseRNA/$relative"
    }
}

$h3Url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE20nnn/GSE20780/suppl/GSE20780_repset.4162470.smoothedM.bedgraph.gz"
$h3Destination = Join-Path $DataDir "GSE20780_repset.4162470.smoothedM.bedgraph.gz"
if (-not (Test-Path $h3Destination)) {
    curl.exe -L --fail --retry 3 --output $h3Destination $h3Url
}
