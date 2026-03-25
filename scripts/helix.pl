#!/usr/bin/perl -w
# calculate the helix lattice point coordinates
# need first and last residue numbers of a helix
#
# Usage:
# helix.pl VHFTAEEKAAVTSLWSKMNVEEAGGEALGRLLVVYPWTQRFFDSFGNLSSPSAILGNPKVKAHGKKVLT 3  31   test
#         

$ss=shift;  # amino acid sequence
$ri=shift;  # first residue number
$rl=shift;  # last residue number
$out=shift; # output filename
#length of helix
#
$hlen=$rl-$ri + 1 ; # Total helix length  number of residues in helix and 2 before and after the helix residues
$pageht=(($hlen/4 + 1 )* 24 + 72); # Page hight
$pageht=792 if $pageht<792;
$hi=$ri-1; # initial residue number in the helix

#$unit=1;
#$ss="VHFTAEEKAAVTSLWSKMNVEEAGGEALGRLLVVYPWTQRFFDSFGNLSSPSAILGNPKVKAHGKKVLTSFGDAIKNMDNLKPAFAKLSELHCDKLHVDPENFKLLGNVMVIILATHFGKEFTPEVQAAWQKLVSAVAIALAHKY";
@seq=split //,$ss;
@latt=();
$nx=0.0;        # initial cooridnates for x and y 
$ny=0.0;
$hr=$hi;     # residue number on the lattice

%vti=(0=>12,               # Inital points of the vertical lines
	  18=>18,
	  36=>0,
	  54=>6,
	  72=>12
	 );

@dgi=("36_0","54_6");

for($i=0;$i<$hlen;$i++){
	$nx= ($i+2) % 4 * 18;
#	$nx= ($i+2) % 4;
#	$yel=$i/4;
#	$ny= $i * 0.32;
	$ny= $i * 6;
	if($nx == 0){
		push @latt,[72,$ny,$hr];
		$vtl{72}=$ny;
		push @dgi,"72_".$ny;

		if($ny == 12){
			push @hrztl,[36,0,72,$ny]
		}else{
			push @hrztl,[0,$hyi,72,$hyi+24];

		}
		$hyi=$ny;
	}
	push @latt,[$nx,$ny,$hr];
	$vtl{$nx}=$ny;
	$hr++;
# Calculate the diagonal lines
	$nz= $nx + $ny - 72;
	if ($nz<0){
		$nn=(12 - $nz)/24;
		$dx=72 - ($nn*18);
		$dy=12 - ($nn*6);
	}else{
		$dx=72;
		$dy=$nz;
	}
	$din=$dx ."_".$dy;
	$dgln{$din}=[$nx,$ny] unless $dy == $ny;
}
push @hrztl,[0,$hyi,$nx,$ny] unless $nx == 0;


#open OUT,">helix.ps" or die "Couldn't open output file helix.ps";
$out .= ".ps";
open OUT,">$out" or die "Couldn't open output file helix.ps";
print OUT "\%!PS
<< /PageSize [612 $pageht]
>> setpagedevice
/putcir {moveto 0 360 arc} def
/ellipse {
	gsave
	1 setgray
	7 dict begin
	/endangle exch def
	/startangle exch def
	/yradius exch def
	/xradius exch def
	/yC exch def
	/xC exch def
	/savematrix matrix currentmatrix def % save current transformation matrix
	xC yC translate
	xradius yradius scale
	0 0 1 startangle endangle arc fill
	savematrix setmatrix
	end
	grestore
} def
/showcenter {moveto dup stringwidth pop -2 div -2.5 rmoveto show} def
/drawline {moveto lineto} def

306 300 translate
%%306 20 translate  %% to start from bottom

gsave
1.5 setlinewidth\n";


for($i=0;$i<@hrztl;$i++){
	printf OUT "%d %d %d %d drawline\n",${$hrztl[$i]}[0],${$hrztl[$i]}[1],${$hrztl[$i]}[2],${$hrztl[$i]}[3];
}
print OUT "stroke\n";

print OUT "[2 2] 0 setdash\n";
print OUT "1.2 setlinewidth\n";

for($i=0;$i<@dgi;$i++){
	@tmp=split /_/,$dgi[$i]; 

	next unless exists $dgln{$dgi[$i]};
	printf OUT "%d %d %d %d drawline\n",$tmp[0],$tmp[1],${$dgln{$dgi[$i]}}[0], ${$dgln{$dgi[$i]}}[1];
}
print OUT "stroke\n";
print OUT "[1 1] 0 setdash\n";
print OUT "1 0 0 setrgbcolor\n";

foreach $x (sort {$a<=>$b} keys %vtl){
   	next if $vti{$x} == $vtl{$x};
	printf OUT "%d %d %d %d drawline\n",$x,$vti{$x},$x,$vtl{$x};
}

print OUT "stroke\n";

print OUT "grestore\n";

print OUT "0 setgray
/Times-Roman findfont
8 scalefont setfont
\n";
		
for($i=0;$i<@latt;$i++){
#	printf OUT "newpath %d %d 8 4 0 360 ellipse\n",${$latt[$i]}[0],${$latt[$i]}[1];     # To draw elipses
#	printf OUT "(%s%d) %d %d showcenter\n",$seq[${$latt[$i]}[2]],${$latt[$i]}[2],${$latt[$i]}[0],${$latt[$i]}[1];  # To print with residue number
	printf OUT "newpath %d %d 5 4 0 360 ellipse\n",${$latt[$i]}[0],${$latt[$i]}[1];   # To draw circle
	printf OUT "(%s) %d %d showcenter\n",$seq[${$latt[$i]}[2]],${$latt[$i]}[0],${$latt[$i]}[1];  # To print without residue number
}
print OUT "showpage\n";
close(OUT);
