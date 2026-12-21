# usage: gap -q hol.g  after  Read("gens.g")  (the wrapper passes the file name in the variable INFILE)
Read(INFILE);
N := Length(comps[1].blocks);
full := Factorial(N)^N;
for c in comps do
  gens := c.gens;
  if Length(gens) = 0 then
    Print(c.name, " | no loops\n");
    continue;
  fi;
  # start from a few generators, then add any that are not yet inside
  K := Group(gens{[1..Minimum(20, Length(gens))]});
  for x in gens do
    if not x in K then K := ClosureGroup(K, x); fi;
  od;
  sym := Action(K, c.blocks, OnSets);
  H := Size(K) / Size(sym);
  # signs of the kernel: does the kernel contain an element odd on a single block?
  Print(c.name, " | grids ", c.grids, " exhausted ", c.exhausted, " | loop gens ", Length(gens),
        " | |K| ", Size(K), " | symbol image ", Size(sym),
        " | index of H in S_N^N ", full / H, "\n");
od;
QUIT;
