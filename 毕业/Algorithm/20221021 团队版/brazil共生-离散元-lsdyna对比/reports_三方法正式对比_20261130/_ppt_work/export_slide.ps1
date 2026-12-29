$ErrorActionPreference='Stop'
$ppt = New-Object -ComObject PowerPoint.Application
$ppt.Visible = [Microsoft.Office.Core.MsoTriState]::msoTrue
$pres = $ppt.Presentations.Open('D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比\reports_三方法正式对比_20261130\巴西劈裂-三方法正式对比_分区_共生D_LSDYNA.pptx', $false, $false, $false)
$pres.Slides.Item(1).Export('D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比\reports_三方法正式对比_20261130\_ppt_work\slide1_preview.png', 'PNG', 1920, 1080)
$pres.Close()
$ppt.Quit()
[System.Runtime.Interopservices.Marshal]::ReleaseComObject($pres) | Out-Null
[System.Runtime.Interopservices.Marshal]::ReleaseComObject($ppt) | Out-Null
Write-Host 'EXPORTED'
