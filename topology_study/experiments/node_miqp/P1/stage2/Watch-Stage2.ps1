# Local, event-driven companion to Collect-Stage2.ps1. Compatible with Windows PowerShell 5.1.
[CmdletBinding()]
param(
    [string]$Destination,
    [ValidatePattern('^i-[0-9a-f]{8,17}$')][string]$InstanceId,
    [string]$Region='us-east-1',
    [string]$AwsPath,
    [switch]$NoBalloon,
    [switch]$SelfTest
)
$ErrorActionPreference='Stop'
$utf8 = New-Object Text.UTF8Encoding($true)

function Get-StageState([string[]]$Lines,[string]$Record,[datetime]$Now) {
    $last = [string]$Lines[-1]
    if ($Record) {
        if ($Record -match '^name=P13S82to86(?:_\d+)? exit=0 archive_sha256=[0-9a-f]{64} file_hashes_checked=[1-9]\d*$') {
            return 'verified'
        }
        return 'failed'
    }
    if ($last -match 'Z ERROR ') { return 'failed' }
    if ($Lines -match 'Z SSH 0 .*\bFAILED\b') { return 'job-error' }
    if ($last -notmatch '^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\dZ) ') { return 'unknown' }
    $stamp=[DateTimeOffset]::Parse($Matches[1],[Globalization.CultureInfo]::InvariantCulture).UtcDateTime
    $age=($Now-$stamp).TotalMinutes
    if ($last -match 'SSH 0 [0-9a-f]{64} |Archive SHA256|Transfer incomplete') {
        if ($age -ge 15) { return 'transfer-delay' }
        return 'transfer'
    }
    $recent=@($Lines | Select-Object -Last 5)
    if ($age -ge 5 -or @($recent -match 'Z SSH [1-9]').Count -ge 5) { return 'offline' }
    if ($last -match 'Z SSH 0 completed 640\b') { return 'checking' }
    if ($last -match 'Z SSH 0 completed \d+\b') { return 'running' }
    return 'retry'
}

if ($SelfTest) {
    $now=[datetime]::UtcNow
    $prefix=$now.ToString('u')
    $row="$prefix SSH 0 completed 41 START RAND-H2"
    $sha='a'*64
    $success="name=P13S82to86 exit=0 archive_sha256=$sha file_hashes_checked=6460"
    $cases=@(
        @{s='running';l=$row},@{s='checking';l="$prefix SSH 0 completed 640 DONE"},
        @{s='transfer';l="$prefix SSH 0 $sha  P13S82to86.tar.gz"},
        @{s='transfer-delay';l="$($now.AddMinutes(-16).ToString('u')) Archive SHA256 verified"},
        @{s='offline';l="$($now.AddMinutes(-6).ToString('u')) SSH 0 completed 3"},
        @{s='offline';l=(@("$prefix SSH 255")*5)},@{s='retry';l="$prefix SSH 255"},
        @{s='failed';l="$prefix ERROR checksum"},@{s='failed';l=$row;r=$success.Replace('exit=0','exit=1')},
        @{s='failed';l=$row;r=$success.Replace('6460','0')},@{s='verified';l=$row;r=$success},
        @{s='job-error';l=@("$prefix SSH 0 completed 1 FAILED test",$row)}
    )
    foreach ($c in $cases) {
        $actual=Get-StageState @($c.l) $c.r $now
        if ($actual -ne $c.s) { throw "Expected $($c.s), got $actual" }
    }
    Write-Output "$($cases.Count) watcher cases passed"
    return
}

if (!$Destination) { throw 'Missing destination' }
$dir=(Resolve-Path -LiteralPath $Destination).Path
$log=Join-Path $dir 'collector.log'
$marker=Join-Path $dir 'copied.txt'
$status=Join-Path $dir 'STATUS.md'
$alerts=Join-Path $dir 'alerts.log'
$total=((Get-Content -LiteralPath (Join-Path $dir 'gates\launch.json') -Raw | ConvertFrom-Json).jobs.psobject.Properties | Measure-Object).Count
if ($total -ne 640 -or ![IO.File]::Exists($log)) { throw 'Unexpected batch' }
$messages=@{
    running='服务器正在计算'; checking='640 个任务已完成，正在汇总和校验'
    retry='等待下一次连接'; offline='连续 5 次连接失败或 5 分钟没有心跳，请检查本机收取程序和网络'
    transfer='正在收取归档并校验文件'; 'transfer-delay'='收取超过 15 分钟没有进展，请检查网络和磁盘'
    verified='结果已下载，归档和逐文件校验通过'; failed='运行或收取失败，请查看收取日志'
    'job-error'='服务器报告任务失败，请检查运行日志'; unknown='暂时无法识别收取状态'
}
function Send-StageNotice([string]$Message,[bool]$Warn) {
    [IO.File]::AppendAllText($alerts,"$([datetime]::UtcNow.ToString('u')) $Message" + [Environment]::NewLine,$utf8)
    if ($NoBalloon) { return }
    $icon=$null
    try {
        Add-Type -AssemblyName System.Windows.Forms
        $icon=New-Object System.Windows.Forms.NotifyIcon
        $icon.Icon=[Drawing.SystemIcons]::Information
        $icon.Visible=$true
        $kind=if ($Warn) { 'Warning' } else { 'Info' }
        $icon.ShowBalloonTip(10000,'Topo · P1.3', $Message,$kind)
        Start-Sleep -Seconds 12
    } catch {
        [IO.File]::AppendAllText($alerts,"Desktop notification unavailable." + [Environment]::NewLine,$utf8)
    } finally { if ($icon) { $icon.Dispose() } }
}
function Write-StageOverview([string]$Message,[string]$ServerState) {
    $clock=[DateTimeOffset]::UtcNow.ToOffset([TimeSpan]::FromHours(8)).ToString('yyyy-MM-dd HH:mm:ss')
    $lines=@('# P1.3 第二阶段','', "**$Message**",'', "已完成 $count / $total 个基线日。北京时间 $clock 更新。",'',
             "服务器状态为$ServerState。",'', '[收取日志](collector.log)')
    if ($state -eq 'verified') {
        $lines+='[96 个开发算例合并报告](P13S82to86/REPORT.md)'
        $lines+='[新增 80 个算例报告](P13S82to86/STAGE2.md)'
    }
    if ([IO.File]::Exists($alerts)) { $lines+='[通知记录](alerts.log)' }
    [IO.File]::WriteAllLines($status,[string[]]$lines,$utf8)
}
function Get-InstanceState {
    if (!$InstanceId -or !$AwsPath -or ![IO.File]::Exists($AwsPath)) { return 'unknown' }
    $env:AWS_CLI_AUTO_PROMPT='off'
    $env:AWS_EC2_METADATA_DISABLED='true'
    try {
        $value=& $AwsPath ec2 describe-instances --instance-ids $InstanceId --region $Region --query 'Reservations[0].Instances[0].State.Name' --output text --no-cli-pager --cli-connect-timeout 8 --cli-read-timeout 12 2>$null
        if ($LASTEXITCODE -eq 0 -and $value -in @('running','stopping','stopped','pending','terminated','shutting-down')) { return $value }
    } catch { }
    return 'unknown'
}

$lock=[IO.File]::Open((Join-Path $dir 'monitor.lock'),'OpenOrCreate','ReadWrite','None')
$listener=[IO.FileSystemWatcher]::new($dir,'collector.log')
$listener.NotifyFilter=[IO.NotifyFilters]'LastWrite, Size'
$eventId="TopoP13-$PID"
$null=Register-ObjectEvent -InputObject $listener -EventName Changed -SourceIdentifier $eventId
$listener.EnableRaisingEvents=$true
$count=0
$previous=''
try {
    do {
        $tail=@(Get-Content -LiteralPath $log -Tail 120)
        $record=if ([IO.File]::Exists($marker)) { [IO.File]::ReadAllText($marker).Trim() } else { '' }
        $state=Get-StageState $tail $record ([datetime]::UtcNow)
        $lastOk=@($tail -match 'Z SSH 0 completed \d+')
        if ($lastOk.Count -and $lastOk[-1] -match 'completed (\d+)') { $count=$Matches[1] }
        if ($state -eq 'verified') { $count=$total }
        $health=if ($state -in 'running','checking','job-error') {'SSH 可达'} elseif ($state -in 'transfer','verified') {'等待归档后的自动停机检查'} else {'待核实'}
        Write-StageOverview $messages[$state] $health
        if ($previous -ne $state -and $state -in 'job-error','offline','transfer-delay','verified','failed') {
            Send-StageNotice "$($messages[$state])。已完成 $count / $total。" ($state -ne 'verified')
        }
        $previous=$state
        if ($state -in 'verified','failed') { break }
        $null=Wait-Event -SourceIdentifier $eventId -Timeout 60
        Remove-Event -SourceIdentifier $eventId -ErrorAction SilentlyContinue
    } while ($true)
    if ($InstanceId -and $AwsPath) {
        # Check the one instance once the server's 20-minute collection window has elapsed.
        $when=if ($record) { [IO.File]::GetLastWriteTimeUtc($marker) } else { [datetime]::UtcNow }
        $seconds=[math]::Ceiling(($when.AddMinutes(22)-[datetime]::UtcNow).TotalSeconds)
        if ($seconds -gt 0) { Start-Sleep -Seconds $seconds }
        $result=Get-InstanceState
        if ($result -eq 'stopping') { Start-Sleep -Seconds 120; $result=Get-InstanceState }
        if ($result -eq 'unknown') { $result='AWS 状态未能确认，请核对登录状态及实例是否已停止' }
        Write-StageOverview $messages[$state] $result
        if ($result -ne 'stopped') { Send-StageNotice "请核对实例。$result" $true }
    }
} catch {
    Send-StageNotice "监听中断。$($_.Exception.Message)" $true
    throw
} finally { Unregister-Event -SourceIdentifier $eventId -ErrorAction SilentlyContinue; $listener.Dispose(); $lock.Dispose() }
