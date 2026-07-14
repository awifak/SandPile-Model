proc iml;
   /* Abelian sandpile toppling (from The_intuitive_version_Sandpile.sas),
      instrumented to record the avalanche size of each dropped grain so the
      distribution can be analysed the way Random_Sandpile_code.sas does. */
   Tas = j(50, 50, 0);
   n = nrow(Tas);
   centre = ceil(n/2);
   Ngrains = 250;
   Size = j(1, Ngrains, 0);           /* number of topplings per grain (avalanche size) */
   do g = 1 to Ngrains;
      Tas[centre, centre] = Tas[centre, centre] + 1;
      repeat = 1;
      do while (repeat);
         repeat = 0;
         do r = 1 to 50;
            do c = 1 to 50;
               if Tas[r,c] >= 4 then do;
                  Tas[r,c] = Tas[r,c] - 4;
                  Size[g] = Size[g] + 1;        /* count this topple */
                  if r > 1  then Tas[r-1,c] = Tas[r-1,c] + 1;
                  if r < 50 then Tas[r+1,c] = Tas[r+1,c] + 1;
                  if c > 1  then Tas[r,c-1] = Tas[r,c-1] + 1;
                  if c < 50 then Tas[r,c+1] = Tas[r,c+1] + 1;
                  repeat = 1;
               end;
            end;
         end;
      end;
   end;

   /* Avalanche-size distribution and log-log export (from Random_Sandpile_code.sas) */
   Size_pos = Size[loc(Size > 0)];       /* to filter out size = 0 */
   call tabulate(valueS, countS, Size_pos);
   frequencyS = countS/sum(countS);
   log_freq_size = log(countS/sum(countS));
   log_size = log(valueS);
   create log_size_distribution var {"valueS" "frequencyS" "log_size" "log_freq_size"};
   append;
   close log_size_distribution;
quit;

/* Distribution log-log des tailles d'avalanche (1/f noise) */
proc sgplot data=log_size_distribution;
scatter x=valueS y=frequencyS / markerattrs = (symbol=circlefilled);
xaxis type=log label="Avalanche size" grid;
yaxis type=log label="Frequency of size" grid;
title "Log-log distribution of avalanche sizes (1/f noise )";
run;

/* La regression : power-law exponent of the avalanche-size distribution */
proc reg data=log_size_distribution(where=(log_Size <= 5));
   model log_freq_size = log_size;
run;
