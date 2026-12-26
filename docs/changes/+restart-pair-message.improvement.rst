An exact restart whose forcing file starts at the restart time now names the record it lacks, instead of saying the first forcing record is past the current time.
- That happens when the restart falls on a record time: give the forcing file the record before it.
- The stop for forcing that starts after the model time now gives the first record's time and the model time.
