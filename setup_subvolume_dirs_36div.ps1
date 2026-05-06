# 36분할 (6x6) 서브볼륨 디렉토리 구조 생성 스크립트
# Spatial Variance 측정용

$rootPath = "D:\260122"
$experimentName = "preISOS_spatial_variance_36div_20pct_overlap"
$datasets = @("d2", "d4", "d5")
$vols = 1
$subdivFactors = @(6, 6)  # 6x6 분할 (36개)

$expBase = Join-Path $rootPath "data" "experiments" $experimentName

Write-Host "========== 36분할 디렉토리 생성 ==========" -ForegroundColor Green
Write-Host "실험명: $experimentName" -ForegroundColor Yellow
Write-Host "분할: $($subdivFactors[0])x$($subdivFactors[1]) = $($subdivFactors[0] * $subdivFactors[1])개" -ForegroundColor Yellow

foreach ($dataset in $datasets) {
    Write-Host "`n[$dataset]" -ForegroundColor Cyan
    
    for ($vol = 1; $vol -le $vols; $vol++) {
        $totalSubvols = $subdivFactors[0] * $subdivFactors[1]
        
        for ($subvol = 1; $subvol -le $totalSubvols; $subvol++) {
            $subvolFolder = "{0}_vol{1:d2}_sub{2:d2}" -f $dataset, $vol, $subvol
            
            # layers 디렉토리
            $layersDir = Join-Path $expBase "layers" $dataset $subvolFolder
            New-Item -ItemType Directory -Path $layersDir -Force | Out-Null
            
            # bscan 디렉토리
            $bscanDir = Join-Path $expBase "bscan" $dataset $subvolFolder
            New-Item -ItemType Directory -Path $bscanDir -Force | Out-Null
            
            # enface 디렉토리
            $enfaceDir = Join-Path $expBase "enface" $dataset $subvolFolder
            New-Item -ItemType Directory -Path $enfaceDir -Force | Out-Null
            
            # debug 디렉토리
            $debugDir = Join-Path $expBase "debug" $dataset $subvolFolder
            New-Item -ItemType Directory -Path $debugDir -Force | Out-Null
            New-Item -ItemType Directory -Path (Join-Path $debugDir "raw_dump") -Force | Out-Null
            New-Item -ItemType Directory -Path (Join-Path $debugDir "stage_dump") -Force | Out-Null
            
            Write-Host "  ✓ sub$($subvol): $(Get-Item $layersDir).Name" -ForegroundColor Green
        }
    }
}

Write-Host "`n완료! 36분할 디렉토리 구조 생성됨" -ForegroundColor Green
Write-Host "구조:`n  $experimentName/`n  ├── layers/d{2,4,5}/d{id}_vol01_sub{01-36}/`n  ├── bscan/d{2,4,5}/d{id}_vol01_sub{01-36}/`n  ├── enface/d{2,4,5}/d{id}_vol01_sub{01-36}/`n  └── debug/d{2,4,5}/d{id}_vol01_sub{01-36}/" -ForegroundColor Yellow
