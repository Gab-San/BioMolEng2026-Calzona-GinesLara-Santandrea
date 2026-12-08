# Best et al. smooth native atomic-contact fraction Q (VMD)
# Usage: vmd -dispdev text -e atomq.tcl -args PSF DCD [TIMESTEP DCDFREQ OUTPUT_DIR STEP TIME_UNIT]
# Defaults: 2.0 fs, 250 steps per DCD frame, analysis, 1 frame, ps.
# Self-contained; no VMDextensions.tcl required.
# Reference: first DCD frame; distances in Angstrom.
# Requires whole protein coordinates (no periodic-boundary splitting).

# Sum continuous native-contact weights. The stable logistic form avoids
# overflow for very large distances. Each pair is {a b lambda*r0}.
proc soft_contact_sum {contacts coords beta} {
    set sum 0.0
    foreach contact $contacts {
        lassign $contact a b threshold
        set r [veclength [vecsub [lindex $coords $a] [lindex $coords $b]]]
        set z [expr {$beta * ($r - $threshold)}]
        if {$z > 0} {
            set e [expr {exp(-$z)}]
            set weight [expr {$e / (1.0 + $e)}]
        } else {
            set weight [expr {1.0 / (1.0 + exp($z))}]
        }
        set sum [expr {$sum + $weight}]
    }
    return $sum
}

# Keep the analysis inside a procedure so Tcl errors stop the entire analysis,
# rather than allowing VMD's -e command reader to continue with later commands.
proc run_atomq {arguments} {
    set nargs [llength $arguments]
    if {$nargs < 2 || $nargs > 7} {
        error {Usage: vmd -dispdev text -e atomq.tcl -args PSF DCD [TIMESTEP DCDFREQ OUTPUT_DIR STEP TIME_UNIT]}
    }

    set psf_file [lindex $arguments 0]
    set dcd_file [lindex $arguments 1]
    set timestep 2.0
    set dcdfreq 250
    set output_dir analysis
    set step 1
    set time_unit ps

    foreach var {timestep dcdfreq output_dir step time_unit} idx {2 3 4 5 6} {
        if {$nargs > $idx} {set $var [lindex $arguments $idx]}
    }

    foreach f [list $psf_file $dcd_file] {
        if {![file isfile $f] || ![file readable $f]} {
            error "Cannot read input file: $f"
        }
    }
    if {![string is double -strict $timestep] || !($timestep > 0 && $timestep < Inf)} {
        error "TIMESTEP must be a finite positive number (fs)"
    }
    foreach var {dcdfreq step} {
        set value [set $var]
        if {![string is integer -strict $value] || $value <= 0} {
            error "$var must be a positive integer"
        }
    }
    if {$time_unit ni {ps ns}} {error "TIME_UNIT must be ps or ns"}
    if {[file exists $output_dir] && ![file isdirectory $output_dir]} {
        error "Output path exists but is not a directory: $output_dir"
    }

    puts "Info) Arguments passed: $arguments"
    puts "Info) Timestep: $timestep fs; DCDfreq: $dcdfreq; stride: $step; output: $output_dir; time unit: $time_unit"

    set molid [mol new $psf_file type psf waitfor all]
    mol addfile $dcd_file type dcd waitfor all molid $molid
    set nf [molinfo $molid get numframes]
    if {$nf < 1} {error "No trajectory frames loaded"}

    # Best et al.: native heavy-atom pairs within 4.5 A, separated
    # by more than three residues; smooth distance-dependent weights.
    set cutoff 4.5
    set minSeqSep 3
    set beta 5.0
    set lambda 1.8
    set sel [atomselect $molid "protein and noh"]
    if {[$sel num] == 0} {error "Protein heavy-atom selection is empty"}
    $sel frame 0

    # Map global atom indices to positions in the selected coordinate list.
    # VMD residue is an internal residue index, unlike PDB resid labels.
    set pos 0
    foreach idx [$sel get index] residue [$sel get residue] {
        set indexToPos($idx) $pos
        set indexToResid($idx) $residue
        incr pos
    }
    set reference [$sel get {x y z}]
    lassign [measure contacts $cutoff $sel $sel] left right
    set filteredContacts {}
    foreach i $left j $right {
        if {$i == $j} {continue}
        if {abs($indexToResid($i) - $indexToResid($j)) <= $minSeqSep} {continue}
        # Canonicalize pairs and remove duplicates regardless of VMD ordering.
        set key [list [expr {min($i,$j)}] [expr {max($i,$j)}]]
        if {[info exists seen($key)]} {continue}
        set seen($key) 1
        set a $indexToPos($i)
        set b $indexToPos($j)
        set r0 [veclength [vecsub [lindex $reference $a] [lindex $reference $b]]]
        if {$r0 >= $cutoff} {continue}
        lappend filteredContacts [list $a $b [expr {$lambda * $r0}]]
    }
    set nNative [llength $filteredContacts]
    if {$nNative == 0} {
        error "No native contacts found. Check selection and reference structure."
    }
    puts "Info) Loaded $nf frames; number of native contacts: $nNative"
    puts "Warning: assumes the protein is whole under periodic boundary conditions."

    file mkdir $output_dir
    set output_file [file join $output_dir qvalue.dat]
    set out [open $output_file w]
    fconfigure $out -encoding utf-8 -translation lf
    puts $out "Time ($time_unit)\tQ\tNative contacts"
    # Third column now contains the effective (fractional) retained-contact count.

    # Preserve original starting frame 1; frame 0 defines the reference.
    # Step is the stride of sampled trajectory frames.
    for {set f 1} {$f < $nf} {incr f $step} {
        $sel frame $f
        set coords [$sel get {x y z}]
        set nRetained [soft_contact_sum $filteredContacts $coords $beta]
        set q [expr {$nRetained / $nNative}]
        set time_ps [expr {$f * $dcdfreq * $timestep / 1000.0}]
        if {$time_unit eq "ns"} {
            set time [expr {$time_ps / 1000.0}]
        } else {
            set time $time_ps
        }
        puts $out [join [list $time $q $nRetained] "\t"]
    }
    close $out
    $sel delete
    puts "Q-value calculation completed: [file normalize $output_file]"
}

if {[catch {run_atomq $argv} err options]} {
    puts stderr "Error) $err"
    puts stderr [dict get $options -errorinfo]
    exit 1
}
exit 0
