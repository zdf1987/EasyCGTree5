#!/usr/bin/perl
#
# BuildHMM - build a profile HMM database for EasyCGTree from gene families
# Part of EasyCGTree 5.1, by Dao-Feng Zhang
#
# Each FASTA file in the input directory holds the protein sequences of one gene family. The families are
# aligned with MUSCLE (unless they are already aligned), a profile HMM is built for each with hmmbuild, and
# all HMMs are written into one file in the 'HMM' directory of EasyCGTree, ready for 'EasyCGTree.pl -hmm'.
# Only core Perl modules are used; the script can be called from any directory.
#
use warnings;
use strict;
use Getopt::Long;
use File::Copy qw(copy);
use File::Path qw(mkpath rmtree);
use File::Basename qw(basename dirname);
use File::Spec;
use Cwd qw(abs_path);
use FindBin qw($RealBin);
use POSIX ();

$| = 1;

my $VERSION = "5.1";    # version of EasyCGTree
my $UPDATE  = "2026-12-14";
my $START_TIME = time;
my %RUNNING;    # programs running in parallel: pid => job (see sub runJobs)
my @FAILED;     # jobs that failed and were skipped: [step, name, reason]
my ($sec,$min,$hour,$mday,$mon,$year) = localtime($START_TIME);
my $STAMP     = sprintf("%04d-%02d-%02d-%02d-%02d", $year+1900, $mon+1, $mday, $hour, $min);
my $START_STR = sprintf("%02d:%02d:%02d, %04d-%02d-%02d", $hour, $min, $sec, $year+1900, $mon+1, $mday);

my $IS_WIN  = ($^O eq 'MSWin32');
my $EXE     = $IS_WIN ? ".exe" : "";
my $BIN_DIR = (defined $ENV{"ECG_BIN"} && $ENV{"ECG_BIN"} ne "") ? $ENV{"ECG_BIN"} : "$RealBin/bin";   # ECG_BIN: set by EasyCGTree_GUI
my $HMM_DIR = "$RealBin/HMM";

my @usage = qq(
====== BuildHMM (EasyCGTree) ======
     EasyCGTree $VERSION, by Dao-Feng Zhang
     Update $UPDATE

Builds a profile HMM database from gene families for EasyCGTree ('-hmm').

Usage: perl BuildHMM.pl -gc <dir> [Options]

Essential Options:
-gc <String>
	Input directory of gene families: one FASTA file of protein sequences per gene family.
	The file name (without extension) becomes the name of the gene (e.g. 'rpoB.fas' -> 'rpoB').
	White space and the characters / \\ : * ? " < > | ( ) [ ] , ; are replaced by '-' in the names;
	the input files are not changed.

Optional Options:
-outdir <String>
	Directory for the summary, log file and working directory. [default: the directory containing '-gc']
	(The HMM database is always written to the 'HMM' directory of EasyCGTree.)
-name <String>
	Name of the HMM database: 'HMM/<name>.hmm', used as 'EasyCGTree.pl -hmm <name>'.
	[default: the name of the input directory]
-force <no value required>
	Overwrite 'HMM/<name>.hmm' if it already exists.
-aln <no value required>
	The files are already aligned (aligned FASTA); they are not aligned again.
-super5 <Int>
	Families with at least this number of sequences are aligned with 'muscle -super5' (faster, for large
	families); smaller ones with 'muscle -align'. [default: 1000]
-thread <Int>
	Total number of threads used by MUSCLE and hmmbuild; they are shared among the parallel jobs. [default: 4]
-jobs <Int or 'auto'>
	Number of gene families aligned (MUSCLE) and built (hmmbuild) at the same time. [default: auto]
	auto: MUSCLE, half of '-thread' (rounded down, at least 1), but not more than (memory available when the run
	starts)/2 GB; hmmbuild (light), one job per thread. A number from 1 to '-thread' is used for both.
	A family whose job runs out of memory is run again with fewer jobs at the same time. A family that still fails
	is skipped (the reason is given in the log file, and a warning at the end lists the skipped families); if more
	than 20% of the families fail, the run stops.
-help <no value required>
	Display this message.
-options_json <no value required>
	Print the options of this script in JSON format (used by EasyCGTree_GUI) and exit.

Output:
'$HMM_DIR/<name>.hmm'               the HMM database
'<gc>.BuildHMM_summary.txt'          sequences, alignment length and HMM length of each family
'<gc>_BuildHMM_TEM/'                 cleaned sequences, alignments and the HMM of each family
(the summary, log and working directory are written next to the input directory)

);

########## Options ##########
my %opt;
GetOptions(\%opt, "gc:s", "outdir:s", "name:s", "force!", "aln!", "super5:i", "thread:i", "jobs:s", "help!", "options_json!")
	or die "@usage\n\nERROR: Unrecognized option (see above).\n\n";
if ($opt{"options_json"}) {
	&printOptionsJson();
	exit 0;
}
if (!%opt || $opt{"help"}) {
	print @usage;
	exit;
}
&usageError("a directory must be specified for option '-gc'.") unless defined $opt{"gc"} && $opt{"gc"} =~ /\S/;
my $thread = 4;
if (exists $opt{"thread"}) {
	&usageError("'-thread' should be an integer >= 1.") unless defined $opt{"thread"} && $opt{"thread"} >= 1;
	$thread = $opt{"thread"};
}
{
	my $ncpu = &cpuCount();
	if ($ncpu && $thread > $ncpu) {
		print "\nWARNING: '-thread $thread' is larger than the number of CPU cores of this computer ($ncpu); $ncpu threads are used.\n" if exists $opt{"thread"};
		$thread = $ncpu;
	}
}
my ($jobs, $lightJobs, $jobsArg, @jobNotes) = &jobSettings($thread, $opt{"jobs"});
my $super5 = 1000;
if (exists $opt{"super5"}) {
	&usageError("'-super5' should be an integer >= 2.") unless defined $opt{"super5"} && $opt{"super5"} >= 2;
	$super5 = $opt{"super5"};
}

(my $inputArg = $opt{"gc"}) =~ s/[\/\\]+$//;
my $inputDir = File::Spec->rel2abs($inputArg);
&usageError("The input directory '$inputDir' does not exist.") unless -d $inputDir;
$inputDir = abs_path($inputDir);
my $inputName = basename($inputDir);
my $outDir    = dirname($inputDir);
if (defined $opt{"outdir"} && $opt{"outdir"} ne "") {   # '-outdir': all results go there (same layout)
	(my $od = $opt{"outdir"}) =~ s/[\/\\]+$// unless $opt{"outdir"} =~ /^[\/\\]+$/;
	$od = $opt{"outdir"} unless defined $od;
	$outDir = File::Spec->rel2abs($od);
	&usageError("'-outdir $opt{'outdir'}' is a file, not a directory.") if -e $outDir && !-d $outDir;
	$outDir = abs_path($outDir) if -d $outDir;
}
if (!-d $outDir) {
	mkpath($outDir);
	&usageError("The output directory '$outDir' can't be created.") unless -d $outDir;
}
my $TEMdir    = "$outDir/${inputName}_BuildHMM_TEM";

my $dbName;
if (defined $opt{"name"} && $opt{"name"} ne "") {
	$dbName = $opt{"name"};
} else {
	# default: the name of the input directory, with characters other than letters, digits, '.', '_'
	# and '-' replaced by '_' (e.g. spaces)
	($dbName = $inputName) =~ s/[^\w.\-]+/_/g;
	$dbName =~ s/^_+|_+$//g;
	$dbName = "myHMM" if $dbName eq "";
}
$dbName =~ s/\.hmm$//i;
&usageError("'-name $dbName': the name may only contain letters, digits, '.', '_' and '-'.") unless $dbName =~ /^[\w.\-]+$/;
my $dbFile = "$HMM_DIR/$dbName.hmm";
if (-e $dbFile && !$opt{"force"}) {
	&usageError("'$dbFile' already exists. Please choose another name with '-name', or use '-force' to overwrite it.");
}

open(LOG, ">", "$outDir/$inputName.BuildHMM_$STAMP.log") or die "Can't open the log file in '$outDir': $!\n";
$SIG{__DIE__} = sub { print LOG "\nERROR: $_[0]" if defined fileno(LOG); };

&msg("\n====== BuildHMM (EasyCGTree) ======\n	EasyCGTree $VERSION\nby Dao-Feng Zhang\n\n");
&msg("Job Started at: $START_STR\n\nInput directory: $inputDir\nHMM database: $dbFile\n".($opt{"aln"} ? "The input files are treated as alignments (-aln).\n" : "")."Threads: $thread\n".join("", map { "$_\n" } @jobNotes)."\n");


############### Step 1: read and check the gene families ###############
&msg("#============= Step 1: Check the gene families ==============#\n\n");
opendir(my $dh, $inputDir) or &fail("Can't open '$inputDir': $!");
my @files = sort grep { !/^\./ && -f "$inputDir/$_" } readdir($dh);
closedir($dh);
&fail("The input directory '$inputDir' does not contain any files.") unless @files;

my (@fam, %nameOf, @problems);
foreach my $f (@files) {
	my $name = $f;
	$name =~ s/\.(fas|fasta|fa|faa|afa|aln|fst|txt|seq|pep)$//i;
	$name =~ s/[\s\/\\:*?"<>|()\[\],;]+/-/g;
	$name =~ s/^-+|-+$//g;
	if ($name eq "") {
		push @problems, "'$f': no usable name can be derived from the file name.";
		next;
	}
	if ($nameOf{lc $name}) {
		push @problems, "'$nameOf{lc $name}' and '$f' would both get the gene name '$name'.";
		next;
	}
	$nameOf{lc $name} = $f;

	my ($ids, $seqs, $bad, $renamed) = &readFamily("$inputDir/$f");
	if ($bad) {
		push @problems, "'$f': $bad";
		next;
	}
	my $all = join("", map { $seqs->{$_} } @$ids);
	(my $res = $all) =~ s/[-.]//g;
	if (!length $res) {
		push @problems, "'$f': no sequence was found.";
		next;
	}
	my $acgt = ($res =~ tr/ACGTUN//);
	if ($acgt / length($res) > 0.9) {
		push @problems, "'$f' contains nucleotide sequences; protein sequences are needed (EasyCGTree searches proteomes).";
		next;
	}
	if ($opt{"aln"}) {
		my %len = map { length($seqs->{$_}) => 1 } @$ids;
		if (keys %len > 1) {
			push @problems, "'$f' is not an alignment (the sequences have different lengths), but '-aln' was given.";
			next;
		}
	}
	push @fam, { "file" => $f, "name" => $name, "ids" => $ids, "seqs" => $seqs, "n" => scalar @$ids, "renamedIds" => $renamed };
}
&fail("Problems were found in the input files:\n	".join("\n	", @problems)) if @problems;
my $nFam = scalar @fam;
&msg("$nFam gene families were found:\n");
foreach my $fm (@fam) {
	&msg("	$fm->{'name'}	$fm->{'n'} sequences	(file '$fm->{'file'}')".($fm->{'renamedIds'} ? "; duplicate sequence IDs were renamed" : "")."\n");
}
my @few = grep { $_->{"n"} < 3 } @fam;
&msg("\nWARNING: ".scalar(@few)." families have fewer than 3 sequences (".join(", ", map { $_->{'name'} } @few)."); their HMMs will be less sensitive.\n") if @few;
&msg("\n");

&removePath($TEMdir) if -e $TEMdir;
&makeDir("$TEMdir/TEM0_Sequences");
&makeDir("$TEMdir/TEM1_Alignment");
&makeDir("$TEMdir/TEM2_HMMs");

# Cleaned copies: upper case, no white space; '*' at the end removed, other '*' -> 'X'; duplicate IDs made unique.
foreach my $fm (@fam) {
	my $out = "$TEMdir/TEM0_Sequences/$fm->{'name'}.fas";
	open(my $fo, ">", $out) or &fail("Can't open '$out': $!");
	foreach my $id (@{ $fm->{"ids"} }) {
		my $s = $fm->{"seqs"}{$id};
		$s =~ s/\./-/g;
		$s =~ s/-//g unless $opt{"aln"};
		print $fo ">$id\n$s\n";
	}
	close $fo;
}


############### Step 2: alignment ###############
&msg("#============= Step 2: Align the gene families ==============#\n\n");
my $muscle;
$muscle = &tool("muscle5") unless $opt{"aln"};
my @alnJobs;
my @toAlign = grep { !$opt{"aln"} && $_->{"n"} > 1 } @fam;
my ($nj2, $tpj2) = &jobPlan(scalar @toAlign);
foreach my $fm (@fam) {
	my $in  = "$TEMdir/TEM0_Sequences/$fm->{'name'}.fas";
	my $aln = "$TEMdir/TEM1_Alignment/$fm->{'name'}.afa";
	if ($opt{"aln"}) {
		copy($in, $aln) or &fail("Can't copy '$in': $!");
		$fm->{"method"} = "given";
	} elsif ($fm->{"n"} == 1) {
		copy($in, $aln) or &fail("Can't copy '$in': $!");
		$fm->{"method"} = "single sequence";
	} else {
		my $an = ($fm->{"n"} >= $super5) ? "-super5" : "-align";
		$fm->{"method"} = "muscle $an";
		push @alnJobs, {
			"name" => $fm->{"name"},
			"cmd"  => [$muscle, $an, $in, "-output", $aln, "-threads", $tpj2],
			"log"  => "$TEMdir/TEM1_Alignment/$fm->{'name'}.muscle.log",
			"post" => sub {
				my ($job, $rc) = @_;
				return if $rc == 0 && -s $aln;
				unlink $aln;
				return "MUSCLE failed to align '$in' (exit code $rc).".($rc >= 128 ? " The process was killed, probably because it ran out of memory." : "").&logTail($job->{"log"});
			},
		};
	}
}
if (@alnJobs) {
	&msg("Aligning ".scalar(@alnJobs)." gene families with MUSCLE ($nj2 at a time, $tpj2 thread(s) each):\n");
	my %bad = map { $_->{"name"} => 1 } &runJobs("Step 2 (MUSCLE)", "	Aligning", \@alnJobs, $nj2);
	$_->{"skipped"} = "alignment failed" foreach grep { $bad{$_->{"name"}} } @fam;
}
foreach my $fm (grep { !$_->{"skipped"} } @fam) {
	my ($ids, $seqs) = &readFamily("$TEMdir/TEM1_Alignment/$fm->{'name'}.afa");
	$fm->{"alnLen"} = @$ids ? length($seqs->{$ids->[0]}) : 0;
}
&msg(($opt{"aln"} ? "The given alignments are used." : scalar(grep { !$_->{"skipped"} } @fam)." families have been aligned.")." Alignments: '$TEMdir/TEM1_Alignment'\n\n");


############### Step 3: profile HMMs ###############
&msg("#============= Step 3: Build the profile HMMs ==============#\n\n");
my $hmmbuild = &tool("hmmbuild");
my @toBuild = grep { !$_->{"skipped"} } @fam;
my ($nj3, $tpj3) = &jobPlan(scalar @toBuild, $lightJobs);
my @hmmJobs;
foreach my $fm (@toBuild) {
	my $aln = "$TEMdir/TEM1_Alignment/$fm->{'name'}.afa";
	my $hmm = "$TEMdir/TEM2_HMMs/$fm->{'name'}.hmm";
	push @hmmJobs, {
		"name" => $fm->{"name"},
		"cmd"  => [$hmmbuild, "--amino", "--informat", "afa", "--cpu", $tpj3, "-n", $fm->{"name"}, $hmm, $aln],
		"log"  => "$TEMdir/TEM2_HMMs/$fm->{'name'}.hmmbuild.log",
		"post" => sub {
			my ($job, $rc) = @_;
			unless ($rc == 0 && -s $hmm) {
				unlink $hmm;
				return "hmmbuild failed for '$aln' (exit code $rc).".&logTail($job->{"log"});
			}
			if (open(my $fh, "<", $hmm)) {
				while (my $l = <$fh>) {
					if ($l =~ /^LENG\s+(\d+)/) { $fm->{"hmmLen"} = $1; last; }
				}
				close $fh;
			}
			return;
		},
	};
}
&msg("Building ".scalar(@hmmJobs)." profile HMMs with hmmbuild ($nj3 at a time, $tpj3 thread(s) each):\n");
my %bad3 = map { $_->{"name"} => 1 } &runJobs("Step 3 (hmmbuild)", "	Building HMMs", \@hmmJobs, $nj3);
$_->{"skipped"} = "hmmbuild failed" foreach grep { $bad3{$_->{"name"}} } @fam;
my @skipped = grep { $_->{"skipped"} } @fam;
my @built = grep { !$_->{"skipped"} } @fam;
&fail("No profile HMM could be built.") unless @built;
$nFam = scalar @built;

# All HMMs in one file.
&makeDir($HMM_DIR);
my $tmpDb = "$TEMdir/$dbName.hmm";
open(my $db, ">", $tmpDb) or &fail("Can't open '$tmpDb': $!");
foreach my $fm (@built) {
	open(my $fh, "<", "$TEMdir/TEM2_HMMs/$fm->{'name'}.hmm") or &fail("Can't open the HMM of '$fm->{'name'}': $!");
	print $db $_ while <$fh>;
	close $fh;
}
close $db;

# The database must be readable by the hmmsearch of EasyCGTree (HMMs of HMMER 3.1+ cannot be read by HMMER 3.0).
my $hmmsearch = &tool("hmmsearch");
my $testOut = "$TEMdir/test_hmmsearch.tbl";
my $testSeq = "$TEMdir/test_sequences.fas";
open(my $ts, ">", $testSeq) or &fail("Can't open '$testSeq': $!");
foreach my $fm (@built) {
	(my $s = $fm->{"seqs"}{ $fm->{"ids"}[0] }) =~ s/[-.]//g;
	print $ts ">$fm->{'name'}\n$s\n";
}
close $ts;
my $rc = &runCapture("$TEMdir/test_hmmsearch.log", $hmmsearch, "--tblout", $testOut, "--cpu", 1, $tmpDb, $testSeq);
if ($rc != 0) {
	my $m = "";
	if (open(my $lh, "<", "$TEMdir/test_hmmsearch.log")) { local $/; $m = <$lh>; close $lh; }
	my $hint = ($m =~ /Unrecognized format/i)
		? "The HMMs were built by a newer HMMER than the 'hmmsearch' in '$BIN_DIR' can read.\nPlease use 'hmmbuild' and 'hmmsearch' of the same HMMER version (e.g. replace both with HMMER 3.4)."
		: "Please see '$TEMdir/test_hmmsearch.log'.";
	&fail("The new HMM database could not be read by '$hmmsearch' (exit code $rc).\n$hint");
}
copy($tmpDb, $dbFile) or &fail("Can't write '$dbFile': $!");
my $nNames = 0;
if (open(my $fh, "<", $dbFile)) { while (<$fh>) { $nNames++ if /^NAME\s/; } close $fh; }
&fail("'$dbFile' contains $nNames HMMs instead of $nFam.") unless $nNames == $nFam;

# Summary table
my $summary = "$outDir/$inputName.BuildHMM_summary.txt";
open(my $so, ">", $summary) or &fail("Can't open '$summary': $!");
print $so "# HMM database '$dbFile' built from '$inputDir'.\n";
print $so join("\t", qw(Gene Input_file Sequences Alignment Alignment_length HMM_length Note)), "\n";
foreach my $fm (@fam) {
	my @note;
	push @note, "fewer than 3 sequences" if $fm->{"n"} < 3;
	push @note, "duplicate sequence IDs renamed" if $fm->{"renamedIds"};
	unshift @note, "SKIPPED: $fm->{'skipped'} (not in the HMM database)" if $fm->{"skipped"};
	print $so join("\t", $fm->{"name"}, $fm->{"file"}, $fm->{"n"}, $fm->{"method"}, $fm->{"alnLen"} // "NA", $fm->{"hmmLen"} // "NA", (@note ? join("; ", @note) : "-")), "\n";
}
close $so;

&msg("$nFam profile HMMs have been built and written to '$dbFile'.\nSummary of the families: '$summary'\n\n");
&msg("Use it with:  perl EasyCGTree.pl -input <your genomes> -hmm $dbName\n\n");
&msg(&failureSummary());
my $el = time - $START_TIME;
&msg(sprintf("Running time: %d d %d h %d min %d sec.\n\nBuildHMM (EasyCGTree %s)\n\n", int($el/86400), int(($el%86400)/3600), int(($el%3600)/60), $el%60, $VERSION));
close LOG;
exit 0;


############################## Subroutines ##############################

sub msg {
	my $m = shift;
	print $m;
	print LOG $m if defined fileno(LOG);
}

sub fail {
	my $m = shift;
	&killJobs();
	my $sum = &failureSummary();
	if ($sum) {
		print "\n\n$sum";
		print LOG "\n\n$sum" if defined fileno(LOG);
	}
	print "\n\nERROR: $m\n\n";
	print LOG "\n\nERROR: $m\n\n" if defined fileno(LOG);
	close LOG if defined fileno(LOG);
	exit 1;
}

sub usageError {
	print @usage, "\nERROR: $_[0]\n\n";
	exit 1;
}

# Full path of a program: the environment variable ECG_<NAME> (e.g. ECG_IQTREE2; set by EasyCGTree_GUI)
# if it is set, otherwise the 'bin' directory ('.exe' is added on Windows).
sub tool {
	my $name = shift;
	$name =~ s/\.exe$//i;
	(my $key = "ECG_".uc($name)) =~ s/[^A-Z0-9_]/_/g;
	my $env = (defined $ENV{$key} && $ENV{$key} ne "") ? 1 : 0;
	my $p = $env ? $ENV{$key} : "$BIN_DIR/$name$EXE";
	unless (-e $p) {
		&fail($env ? "The program '$p' given by the environment variable $key does not exist." : "The program '$name$EXE' cannot be found in '$BIN_DIR'.");
	}
	if (!$IS_WIN && !-x $p) {
		&fail("The program '$p' is not executable. Please run: chmod +x \"$p\"");
	}
	return $p;
}

sub runCapture {
	my ($logfile, @cmd) = @_;
	open(my $oldOut, ">&", \*STDOUT) or die "Can't duplicate STDOUT: $!\n";
	open(my $oldErr, ">&", \*STDERR) or die "Can't duplicate STDERR: $!\n";
	open(STDOUT, ">", $logfile) or die "Can't open '$logfile': $!\n";
	open(STDERR, ">&", \*STDOUT) or die "Can't redirect STDERR: $!\n";
	my $rc = system(@cmd);
	my $err = $!;
	open(STDOUT, ">&", $oldOut) or die "Can't restore STDOUT: $!\n";
	open(STDERR, ">&", $oldErr) or die "Can't restore STDERR: $!\n";
	&fail("Can't execute '$cmd[0]': $err") if $rc == -1;
	return ($rc & 127) ? 128 + ($rc & 127) : ($rc >> 8);
}

sub makeDir {
	my $d = shift;
	mkpath($d) unless -d $d;
	&fail("Permission denied to create directory '$d'.") unless -d $d;
}

sub removePath {
	my $d = shift;
	rmtree($d);
	&fail("'$d' already exists, but permission denied when deleting it.") if -e $d;
}

# Read one FASTA file. Returns (\@ids, \%seq, $note): IDs are the first word of the header (duplicates get
# '_2', '_3' ...); sequences in upper case without white space, '*' at the end removed and other '*' -> 'X'.
# Also returns an error message (undef if the file is fine) and 1 if duplicate IDs were renamed.
sub readFamily {
	my $f = shift;
	my (@ids, %seq, %count, $id, $renamed);
	open(my $fh, "<", $f) or return ([], {}, "can't be opened: $!");
	while (my $l = <$fh>) {
		$l =~ s/\r?\n$//;
		next unless $l =~ /\S/;
		if ($l =~ s/^\>//) {
			($id) = split /\s+/, $l;
			$id = "seq" unless defined $id && $id ne "";
			$count{$id}++;
			if ($count{$id} > 1) {
				$id .= "_$count{$id}";
				$renamed = 1;
			}
			push @ids, $id;
			$seq{$id} = "";
		} elsif (defined $id) {
			$l =~ s/\s+//g;
			$seq{$id} .= uc($l);
		} else {
			close $fh;
			return ([], {}, "does not look like a FASTA file (no '>' before the first sequence line).");
		}
	}
	close $fh;
	return ([], {}, "does not contain any sequence.") unless @ids;
	foreach my $i (@ids) {
		$seq{$i} =~ s/\*+$//;
		$seq{$i} =~ s/\*/X/g;
		return ([], {}, "the sequence '$i' is empty.") if $seq{$i} !~ /[A-Z]/;
	}
	return (\@ids, \%seq, undef, $renamed ? 1 : 0);
}

# Options of this script in JSON format, for EasyCGTree_GUI (JSON::PP is a core module since Perl 5.14).
sub printOptionsJson {
	require JSON::PP;
	my @o = (
		{ "name" => "gc", "type" => "dir", "default" => undef, "required" => 1 },
		{ "name" => "outdir", "type" => "dir", "default" => undef },
		{ "name" => "name", "type" => "text", "default" => undef },
		{ "name" => "force", "type" => "bool", "default" => 0 },
		{ "name" => "aln", "type" => "bool", "default" => 0 },
		{ "name" => "super5", "type" => "int", "default" => 1000, "min" => 2 },
		{ "name" => "thread", "type" => "int", "default" => 4, "min" => 1 },
		{ "name" => "jobs", "type" => "text", "default" => "auto" },
	);
	print JSON::PP->new->canonical(1)->encode({ "script" => "BuildHMM.pl", "version" => $VERSION, "options" => \@o }), "\n";
}

# Number of CPU cores (0 if unknown). Uses only core Perl: nproc / /proc/cpuinfo (Linux),
# sysctl (macOS), NUMBER_OF_PROCESSORS (Windows).
sub cpuCount {
	my $n = "";
	if ($^O eq 'MSWin32') {
		$n = $ENV{"NUMBER_OF_PROCESSORS"} || "";
	} elsif ($^O eq 'darwin') {
		$n = `sysctl -n hw.ncpu 2>/dev/null` || "";
	} else {
		$n = `nproc 2>/dev/null` || "";
		if ($n !~ /\d/ && open(my $fh, "<", "/proc/cpuinfo")) {
			$n = scalar grep { /^processor\s*:/ } <$fh>;
			close $fh;
		}
	}
	$n =~ s/\s+//g;
	return ($n =~ /^\d+$/ && $n > 0) ? $n : 0;
}

########## Parallel jobs ##########

# Number of jobs run at the same time for $n independent tasks, and the number of threads of each job:
# at most $max (default: $jobs; not more than $n) jobs; the '-thread' threads are shared equally among them.
sub jobPlan {
	my ($n, $max) = @_;
	my $nj = defined $max ? $max : $jobs;
	$nj = $n if $n < $nj;
	$nj = 1 if $nj < 1;
	my $tpj = int($thread / $nj);
	$tpj = 1 if $tpj < 1;
	return ($nj, $tpj);
}

# Run a list of jobs, at most $max at the same time. Each job is a hash:
#   name   => name shown in messages (genome or gene)
#   cmd    => [program, arguments]  (run without a shell)
#   log    => file receiving the screen output (stdout and stderr) of the program
#   memlog => another log file of the program, searched for 'out of memory' messages (optional)
#   env    => {NAME => value}       (environment variables for this job only)
#   pre    => sub { }               (run just before the job is started, e.g. preparing its input)
#   post   => sub { my ($job, $exitCode) = @_; }   (run when the job has finished; checks its results and
#             returns nothing if the job succeeded, otherwise the reason of the failure)
# A job that ran out of memory is run again after the others, with half as many jobs at the same time, then
# one at a time (a program cannot be given a fixed amount of memory, but fewer jobs leave more for each).
# A job that still fails is skipped and the others continue: the reason is written to the log file, and a warning
# is given at the end of the run (sub failureSummary). If more than 20% of the jobs fail, the run stops (sub fail).
# Returns the failed jobs.
sub runJobs {
	my ($step, $label, $jobList, $max) = @_;
	my $total = scalar @$jobList;
	return () unless $total;
	$max = 1 if !$max || $max < 1;
	my @rounds = ($max);
	push @rounds, int($max / 2) if int($max / 2) > 1;
	push @rounds, 1 if $max > 1;
	my @queue = @$jobList;
	my ($done, @failed) = (0);
	foreach my $r (0..$#rounds) {
		my $m = $rounds[$r];
		my @retry;
		if ($r > 0) {
			&msg("NOTE: $step: ".scalar(@queue)." job(s) ran out of memory and are run again, $m at a time, so that each has more memory: ".join(", ", map { $_->{"name"} } @queue).".\n");
		}
		print "\r$label: $done/$total (".&givePercentage($done, $total).").    ";
		while (@queue || %RUNNING) {
			while (@queue && scalar(keys %RUNNING) < $m) {
				my $job = shift @queue;
				$job->{"pre"}->($job) if $job->{"pre"};
				my $pid = &spawnJob($job);
				$RUNNING{$pid} = $job;
			}
			my ($pid, $status) = &waitJob();
			&fail("Lost track of the running programs ($label).") unless defined $pid;
			my $job = delete $RUNNING{$pid};
			next unless $job;
			my $rc = ($status & 127) ? 128 + ($status & 127) : ($status >> 8);
			my $err = $job->{"post"} ? $job->{"post"}->($job, $rc) : ($rc ? "exit code $rc" : undef);
			if (defined $err && $err ne "") {
				if ($r < $#rounds && &isMemoryFailure($rc, $job)) {
					push @retry, $job;
					print LOG "\nNOTE: $step: '$job->{'name'}' ran out of memory ($m jobs at the same time); it will be run again with fewer jobs at the same time.\n$err\n" if defined fileno(LOG);
					next;
				}
				$done++;
				push @failed, $job;
				my ($first) = split /\n/, $err;
				$first .= " (also with fewer jobs at the same time)" if $r > 0;
				push @FAILED, [$step, $job->{"name"}, $first];
				print "\nWARNING: $step: '$job->{'name'}' failed and is skipped: $first\n";
				print LOG "\nWARNING: $step: '$job->{'name'}' failed and is skipped:\n$err\n" if defined fileno(LOG);
				if (@failed > 0.2 * $total) {
					&fail("$step: ".scalar(@failed)." of $total jobs failed (more than 20%), so the run was stopped.\nThe reasons are given above and in the log file. Please check the input data and the programs in '$BIN_DIR'.");
				}
			} else {
				$done++;
				print LOG "NOTE: $step: '$job->{'name'}' succeeded when run again with $m job(s) at the same time.\n" if $r > 0 && defined fileno(LOG);
			}
			print "\r$label: $done/$total (".&givePercentage($done, $total).").    ";
		}
		print "\n";
		last unless @retry;
		@queue = @retry;
	}
	print LOG "$label: $total jobs finished ($max at a time)".(@failed ? ", ".scalar(@failed)." failed" : "").".\n" if defined fileno(LOG);
	return @failed;
}

# Did a job fail because it ran out of memory? Killed by SIGKILL (Linux OOM killer, macOS memory pressure),
# Windows STATUS_NO_MEMORY, or an 'out of memory' message of the program.
sub isMemoryFailure {
	my ($rc, $job) = @_;
	return 1 if $rc == 137;
	return 1 if $IS_WIN && ($rc == 0xC0000017 || $rc == 0xC000012D);
	foreach my $f (grep { defined && -s } ($job->{"log"}, $job->{"memlog"})) {
		open(my $fh, "<", $f) or next;
		my $size = -s $f;
		seek($fh, $size - 200000, 0) if $size > 200000;
		local $/;
		my $t = <$fh>;
		close $fh;
		return 1 if defined $t && $t =~ /out of memory|bad_alloc|cannot allocate memory|memory allocation failed|not enough memory|insufficient memory|MemoryError|failed to allocate/i;
	}
	return 0;
}

# Warning about the jobs that failed and were skipped (empty if none).
sub failureSummary {
	return "" unless @FAILED;
	my $m = "WARNING: ".scalar(@FAILED)." job(s) failed and were skipped in this run (details in the log file):\n";
	$m .= "	$_->[0]	$_->[1]	$_->[2]\n" foreach @FAILED;
	return "$m\n";
}

# Start one job in the background; returns its process ID.
# Unix/macOS: fork + exec. Windows: system(1, ...) (asynchronous start of a process).
sub spawnJob {
	my $job = shift;
	my @cmd = @{ $job->{"cmd"} };
	my %env = %{ $job->{"env"} || {} };
	my $log = $job->{"log"};
	if ($IS_WIN) {
		local @ENV{keys %env} = values %env;
		my ($oldOut, $oldErr);
		if (defined $log) {
			open($oldOut, ">&", \*STDOUT) or die "Can't duplicate STDOUT: $!\n";
			open($oldErr, ">&", \*STDERR) or die "Can't duplicate STDERR: $!\n";
			open(STDOUT, ">", $log) or die "Can't open '$log': $!\n";
			open(STDERR, ">&", \*STDOUT) or die "Can't redirect STDERR: $!\n";
		}
		my $pid = system(1, @cmd);
		my $err = $!;
		if (defined $log) {
			open(STDOUT, ">&", $oldOut) or die "Can't restore STDOUT: $!\n";
			open(STDERR, ">&", $oldErr) or die "Can't restore STDERR: $!\n";
		}
		&fail("Can't execute '$cmd[0]': $err") if !defined $pid || $pid == -1 || $pid == 0;
		return $pid;
	}
	my $pid = fork();
	&fail("Can't start '$cmd[0]': $!") unless defined $pid;
	if ($pid == 0) {
		# Child process: never returns to the Perl code of the parent.
		$SIG{__DIE__} = 'DEFAULT';
		@ENV{keys %env} = values %env;
		if (defined $log) {
			open(STDOUT, ">", $log) or POSIX::_exit(126);
			open(STDERR, ">&", \*STDOUT) or POSIX::_exit(126);
		}
		{ no warnings 'exec'; exec { $cmd[0] } @cmd; }
		print STDERR "Can't execute '$cmd[0]': $!\n";
		POSIX::_exit(127);
	}
	return $pid;
}

# Wait until one of the running jobs has finished; returns (pid, status).
sub waitJob {
	unless ($IS_WIN) {
		while (1) {
			my $pid = waitpid(-1, 0);
			if ($pid == -1) {
				next if $!{EINTR};
				return (undef);
			}
			return ($pid, $?) if $RUNNING{$pid};
		}
	}
	while (%RUNNING) {
		foreach my $pid (keys %RUNNING) {
			my $r = waitpid($pid, POSIX::WNOHANG());
			return ($pid, $?) if $r == $pid;
			return ($pid, 255 << 8) if $r == -1;
		}
		select(undef, undef, undef, 0.2);
	}
	return (undef);
}

# Stop all running jobs (called on errors).
sub killJobs {
	return unless %RUNNING;
	my @p = keys %RUNNING;
	%RUNNING = ();
	kill(($IS_WIN ? 'KILL' : 'TERM'), @p);
	waitpid($_, 0) foreach @p;
}

# The last lines of a log file, to be shown in an error message.
sub logTail {
	my ($f, $n) = @_;
	$n ||= 15;
	return "" unless defined $f && -s $f;
	open(my $fh, "<", $f) or return "";
	my @l = <$fh>;
	close $fh;
	@l = @l[-$n..-1] if @l > $n;
	return "\nLast messages in '$f':\n".join("", @l);
}

# Memory available (free for new programs) when the run starts, in GB, and how it was found: (GB, text),
# (0, '') if unknown. Uses only core Perl: /proc/meminfo and the cgroup limit of containers and job schedulers
# (Linux), vm_stat (macOS), wmic or PowerShell (Windows). The total memory is used if the available memory
# cannot be determined.
sub availableMemoryGB {
	my ($bytes, $total) = (0, 0);
	if ($^O eq 'MSWin32') {
		my $o = `wmic path Win32_PerfFormattedData_PerfOS_Memory get AvailableBytes 2>NUL` || "";
		($bytes) = $o =~ /(\d{6,})/;
		unless ($bytes) {
			$o = `powershell -NoProfile -Command "(Get-CimInstance Win32_PerfFormattedData_PerfOS_Memory).AvailableBytes" 2>NUL` || "";
			($bytes) = $o =~ /(\d{6,})/;
		}
		unless ($bytes) {
			$o = `wmic ComputerSystem get TotalPhysicalMemory 2>NUL` || "";
			($total) = $o =~ /(\d{6,})/;
			unless ($total) {
				$o = `powershell -NoProfile -Command "(Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory" 2>NUL` || "";
				($total) = $o =~ /(\d{6,})/;
			}
		}
	} elsif ($^O eq 'darwin') {
		# Free, inactive and speculative pages can be used by new programs.
		my $o = `vm_stat 2>/dev/null` || "";
		my ($ps) = $o =~ /page size of (\d+) bytes/;
		if ($ps) {
			my $pages = 0;
			foreach my $k ("free", "inactive", "speculative") {
				$pages += $1 if $o =~ /Pages $k:\s+(\d+)/;
			}
			$bytes = $pages * $ps;
		}
		unless ($bytes) {
			$o = `sysctl -n hw.memsize 2>/dev/null` || "";
			($total) = $o =~ /(\d+)/;
		}
	} else {
		if (open(my $fh, "<", "/proc/meminfo")) {
			my %m;
			while (my $l = <$fh>) {
				$m{$1} = $2 * 1024 if $l =~ /^(\w+):\s+(\d+)\s*kB/i;
			}
			close $fh;
			$bytes = $m{"MemAvailable"} || (($m{"MemFree"} || 0) + ($m{"Buffers"} || 0) + ($m{"Cached"} || 0));
			$total = $m{"MemTotal"} || 0 unless $bytes;
		}
		# A smaller limit set for this process (Docker, Slurm ...): limit minus usage, cgroup v2, then v1.
		foreach my $cg (["/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory.current"],
				["/sys/fs/cgroup/memory/memory.limit_in_bytes", "/sys/fs/cgroup/memory/memory.usage_in_bytes"]) {
			next unless open(my $fh, "<", $cg->[0]);
			my $lim = <$fh>;
			close $fh;
			last unless defined $lim && $lim =~ /^(\d+)\s*$/;
			$lim = $1;
			my $use = 0;
			if (open(my $fu, "<", $cg->[1])) {
				my $u = <$fu>;
				close $fu;
				$use = $1 if defined $u && $u =~ /^(\d+)/;
			}
			my $free = $lim - $use;
			$free = 0 if $free < 0;
			$bytes = $free if $lim > 0 && (!$bytes || $free < $bytes);
			last;
		}
	}
	return ($bytes / 1024**3, "available") if $bytes && $bytes > 0;
	return ($total / 1024**3, "total") if $total && $total > 0;
	return (0, "");
}


# Number of parallel jobs from '-jobs' (a number from 1 to the number of threads, or 'auto') and the memory:
# returns (jobs for programs that need memory, jobs for light programs, value shown as '-jobs', notes).
# auto: light programs one job per thread; the others half of the threads, but at most one job per 2 GB of the
# memory available when the run starts. A number is used for all programs.
sub jobSettings {
	my ($thread, $arg) = @_;
	my @notes;
	my $jobs = int($thread / 2);
	$jobs = 1 if $jobs < 1;
	my ($memGB, $how) = &availableMemoryGB();
	my $uj = defined $arg ? $arg : "auto";
	$uj =~ s/^\s+|\s+$//g;
	if ($uj ne "" && lc($uj) ne "auto") {
		if ($uj =~ /^\d+$/ && $uj >= 1 && $uj <= $thread) {
			my $t = "Parallel jobs: $uj (-jobs $uj)";
			$t .= sprintf(".\nWARNING: %d jobs at the same time may need more than the %s memory of this computer (%.1f GB; about 2 GB per job is recommended). Jobs that run out of memory are run again with fewer jobs at the same time", $uj, $how, $memGB)
				if $memGB && $uj * 2 > $memGB && $uj > 1;
			push @notes, "$t.";
			return ($uj + 0, $uj + 0, $uj + 0, @notes);
		}
		push @notes, "WARNING: '-jobs $uj' is not a number from 1 to the number of threads ($thread); 'auto' is used.";
	}
	my $t = "Parallel jobs (auto): ";
	if ($memGB) {
		my $jm = int($memGB / 2);
		$jm = 1 if $jm < 1;
		$t .= sprintf("%d (half of %d threads: %d; %s memory %.1f GB / 2 GB per job: %d)", ($jm < $jobs ? $jm : $jobs), $thread, $jobs, $how, $memGB, $jm);
		$jobs = $jm if $jm < $jobs;
	} else {
		$t .= "$jobs (half of $thread threads; the memory of this computer could not be determined)";
	}
	push @notes, "$t.";
	return ($jobs, $thread, "auto", @notes);
}

sub givePercentage {
	my $g1 =shift;
	my $g2 =shift;
	return "0.00%" unless $g2;
	return sprintf("%.2f%%", $g1*100/$g2);
}

