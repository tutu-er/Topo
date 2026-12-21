# One-shot local collector for the seed-81 job. Does not start or stop cloud resources.
[CmdletBinding()]
param(
    [Parameter(Mandatory)][ValidatePattern('^[0-9.]+$')][string]$Server,
    [Parameter(Mandatory)][string]$KeyPath,
    [Parameter(Mandatory)][string]$KnownHosts,
    [Parameter(Mandatory)][string]$Destination,
    [ValidatePattern('^P13S81ctl(_[0-9]+)?$')][string]$Control = 'P13S81ctl',
    [ValidatePattern('^P13S81(_[0-9]+)?$')][string]$Name = 'P13S81',
    [int]$PollSeconds = 120,
    [int]$Hours = 12
)
$ErrorActionPreference = 'Stop'
$opt = @('-i',$KeyPath,'-o','IdentitiesOnly=yes','-o','BatchMode=yes','-o','ConnectTimeout=20',
         '-o','ServerAliveInterval=15','-o','ServerAliveCountMax=3',
         '-o',"UserKnownHostsFile=$KnownHosts",'-o','StrictHostKeyChecking=yes')
$login = "ubuntu@$Server"
$target = [IO.Path]::GetFullPath($Destination)
$null = New-Item -ItemType Directory -Path $target -Force
$journal = Join-Path $target 'collector.log'
$until = [DateTime]::UtcNow.AddHours($Hours)
function Write-TransferRecord([string]$Message) {
    Add-Content -LiteralPath $journal -Value ('{0:u} {1}' -f [DateTime]::UtcNow,$Message) -Encoding utf8
}
if (Test-Path -LiteralPath (Join-Path $target 'copied.txt')) { throw 'Already collected.' }
Write-TransferRecord 'Watching the seed-81 batch.'
while ([DateTime]::UtcNow -lt $until) {
    $remote = "cd ~/$Control && if test -s $Name.tar.gz.sha256; then cat $Name.tar.gz.sha256; else echo -n 'completed '; find ~/runs/$Name/jobs -name done.json | wc -l; tail -2 run.log; fi"
    # Do not allow OpenSSH to wait for console input after the parent terminal exits.
    $status = & ssh.exe -n -T @opt $login $remote
    $rc = $LASTEXITCODE
    Write-TransferRecord "SSH $rc $($status -join ' ')"
    if ($rc -eq 0 -and ($status -join '') -match '^([0-9a-f]{64})  P13S81(_[0-9]+)?\.tar\.gz$') {
        $hash = $Matches[1]
        $archive = Join-Path $target "$Name.tar.gz"
        & scp.exe -B -q @opt "$($login):$Control/$Name.tar.gz" $archive
        if ($LASTEXITCODE -eq 0 -and (Get-FileHash -LiteralPath $archive -Algorithm SHA256).Hash -eq $hash) {
            $list = & tar.exe -tzf $archive
            if ($LASTEXITCODE -or !$list -or ($list | Where-Object { !$_.StartsWith("$Name/") -or $_ -match '(^|/)\.\.(/|$)|[:\\]' })) {
                throw 'Invalid archive path.'
            }
            if (Test-Path -LiteralPath (Join-Path $target $Name)) { throw 'Destination already exists.' }
            & tar.exe -xzf $archive -C $target
            if ($LASTEXITCODE) { throw 'Problem extracting archive.' }
            $result = Join-Path $target $Name
            $exitStatus = Get-Content -LiteralPath (Join-Path $result 'exit.status') -Raw
            $checked = 0
            if ($exitStatus.Trim() -eq '0') {
                $manifest = Get-Content -LiteralPath (Join-Path $result 'SHA256SUMS')
                foreach ($line in $manifest) {
                    if ($line -notmatch '^([0-9a-f]{64})  ([A-Za-z0-9_./-]+)$') { throw 'Invalid manifest.' }
                    $expected = $Matches[1]
                    $path = [IO.Path]::GetFullPath((Join-Path $result $Matches[2]))
                    if (!$path.StartsWith($result + '\') -or (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash -ne $expected) { throw "Mismatch at $path" }
                    $checked++
                }
                if ($checked -lt 128 -or !(Test-Path -LiteralPath (Join-Path $result 'REPORT.md'))) { throw 'Incomplete results.' }
            }
            $note = "exit=$($exitStatus.Trim()) archive_sha256=$hash file_hashes_checked=$checked"
            Write-TransferRecord $note
            Set-Content -LiteralPath (Join-Path $target 'copied.txt') -Value $note
            exit ([int]$exitStatus.Trim())
        }
        Write-TransferRecord 'Transfer did not validate, retrying.'
    }
    Start-Sleep -Seconds $PollSeconds
}
throw 'Local monitoring window elapsed. Inspect remote and local logs.'
