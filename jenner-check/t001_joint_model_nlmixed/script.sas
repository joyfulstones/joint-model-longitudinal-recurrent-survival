* This is the program for joint Analysis of Correlated Repeated Measures and Recurrent Events Processes 
* in the Presence of Death;

data one;	/* Repeated measures data */
input id y trt;
aa=2;
cards;
1 1.1 1
1 1.3 1
1 2.5 1
1 2.8 1
2 0.8 0
2 1.2 0
2 1.8 0
3 0.9 1
3 1.1 1
3 1.9 1
4 0.6 0
4 1.2 0
4 1.5 0
4 2.8 0
5 1.2 1
5 1.7 1
5 1.6 1
5 2.4 1
6 0.3 0
6 1.6 0
6 1.6 0
6 2.1 0
7 1.0 1
7 1.6 1
7 2.0 1
8 0.3 0
8 1.0 0
8 1.3 0
8 2.0 0
9 0.6 1
9 1.8 1
9 2.2 1
10 0.6 0
10 1.2 0
10 2.2 0
10 2.5 0
11 1.0 1
11 1.7 1
11 2.0 1
12 0.7 0
12 1.2 0
12 1.9 0
13 0.8 1
13 1.4 1
13 1.7 1
14 0.6 0
14 0.5 0
14 1.9 0
15 1.1 1
15 1.4 1
15 2.3 1
16 0.8 0
16 1.5 0
16 1.6 0
17 0.9 1
17 1.6 1
17 1.8 1
17 2.8 1
18 0.2 0
18 1.1 0
18 2.0 0
18 2.7 0
19 1.0 1
19 1.7 1
19 2.4 1
19 2.7 1
20 0.7 0
20 0.9 0
20 1.8 0
20 2.7 0
;
run;
/*
 Status=1: Recurrent event; Event=2: death; Event=0: indepdent censoring;
*/
data two;
input id stoptime event trt;
aa=1;
cards;
1 2.1 0 1
2 1.1 1 0
2 3.2 1 0
2 6.1 1 0
2 9.0 2 0
3 1.1 1 1
3 4.7 2 1
4 1.2 1 0
4 3.9 0 0
5 2.4 1 1
5 4.3 1 1
5 5.9 1 1
5 8.7 2 1
6 2.1 1 0
6 4.9 1 0
6 8.1 2 0
7 1.8 1 1
7 4.7 1 1
7 5.9 1 1
7 8.6 2 1
8 3.8 2 0
9 1.6 1 1
9 3.4 1 1
9 5.7 1 1
9 6.8 2 1
10 2.5 1 0
10 4.7 2 0
11 2.7 1 1
11 4.3 1 1
11 6.1 1 1
11 8.2 2 1
12 2.3 1 0
12 3.3 2 0
13 2.9 1 1
13 5.3 1 1
13 7.8 2 1
14 1.8 1 0
14 3.6 1 0
14 5.6 1 0
14 7.8 0 0
15 1.0 0 1
16 3.6 2 0
17 1.3 2 1
18 2.0 1 0
18 4.4 1 0
18 6.9 0 0
19 3.1 2 1
20 2.3 1 0
20 4.5 1 0
20 7.9 0 0
;
run;
/* Data for Recurrent Events */
data recur;
set two;
if event=1;
run;
* Get the quantile for recurrent events;
proc univariate data=recur noprint;
var stoptime; 
output out=quant_r pctlpts=0 10 20 30 40 50 60 70 80 90 100 pctlpre=qr; 
run;
data quant_r;
set quant_r;
aa=1;
run;
/* Data for Death */
data death;
set two;
if event=2;
run;
* Get the quantile for death;
proc univariate data=death noprint;
var stoptime; 
output out=quant_d pctlpts=0 10 20 30 40 50 60 70 80 90 100 pctlpre=qd; 
run;
data quant_d;
set quant_d;
aa=1;
run;
* Merge data with the quantiles;
data three;
merge two quant_r quant_d;
by aa;
run;

* Calculate the duration in each quantile interval, together with the indicator of event in each interval;
data four;
set three;
array quant_r {11} qr0 qr10 qr20 qr30 qr40 qr50 qr60 qr70 qr80 qr90 qr100;
array quant_d {11} qd0 qd10 qd20 qd30 qd40 qd50 qd60 qd70 qd80 qd90 qd100;

array dur_r {10} dur_r1-dur_r10;
array dur_d {10} dur_d1-dur_d10;

array event_r {10} event_r1-event_r10;
array event_d {10} event_d1-event_d10;

do i=1 to 10;
	dur_r{i}=0;
	dur_d{i}=0;
end;

do i=1 to 10;
	event_r{i}=0;
	event_d{i}=0;
end;

* For recurrent event;
if event=1 then do;
	do i=2 to 11;
		if stoptime<=quant_r{i} then do;
			event_r{i-1}=1;		/* indicator of recurrent event in each interval */
			i=11;
		end;
	end;
end;

else do; /* If death or censored observation */
	do i=2 to 11;
		if stoptime<=quant_r{i} then do;	/* duration in each recurrent event quantiles */
			dur_r{i-1}=max(stoptime-quant_r{i-1}, 0);
			i=11;
		end;
		else dur_r{i-1}=quant_r{i}-quant_r{i-1};
	end;

	do i=2 to 11;	/* duration in each death event quantiles */
		if stoptime<=quant_d{i} then do;
			event_d{i-1}=(event=2);
			dur_d{i-1}=max(0, stoptime-quant_d{i-1}); 	/* indicator of death event in each interval */
			i=11;
		end;
		else dur_d{i-1}=quant_d{i}-quant_d{i-1};
	end;
end;

run;
data five;
set four one;
run;
data six;
set five;
if stoptime=. then stoptime=y;
run;
