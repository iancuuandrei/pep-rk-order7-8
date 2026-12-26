$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
$bin = '.\target\release\rust_pep.exe'
if (Test-Path '.\target\release\g1c.exe') { $bin = '.\target\release\g1c.exe' }
$jobs = @(
    @('cont84',8,4,7,'c2d1','reach84',7,0.36,0.035,500,3,16),
    @('cont83',8,3,7,'free','reach83',7,0.54,0.025,600,0,20),
    @('cont94',9,4,7,'c2d1','reach94',5,0.52,0.03,450,3,12),
    @('cont95',9,5,7,'c2d1','reach95',5,0.40,0.04,450,3,12),
    @('cont116',11,4,8,'c3d1','drop11',5,0.37,0.04,480,3,12),
    @('cont124',12,4,8,'c2d1','reach124',12,0.36,0.02,700,3,25)
)
foreach ($job in $jobs) {
    $name,$s,$p,$q,$mode,$parents,$count,$radius,$step,$iters,$shape,$polish = $job
    if (Test-Path -LiteralPath "logs/$name.jsonl") {continue}
    $list = "logs/$parents.lst"
    $starts = @(Get-Content -LiteralPath $list).Count * $count
    & $bin --s $s --p $p --q $q --mode $mode --parents $list --starts $starts --radius $radius --radius-step $step --radius-count $count --iters $iters --correct 3 --run $name --shape $shape --polish $polish
    if ($LASTEXITCODE -ne 0) {throw "Failed $name"}
}
