Design PCR primers from DNA sequence. Widely used (190k Google hits for "primer3").
From mispriming libraries to sequence quality data to the generation of internal
oligos, primer3 does it. C, C++ and Perl.

Installing
----------

`sudo apt-get install -y build-essential g++ git`

`git clone https://github.com/primer3-org/primer3.git primer3`

`cd primer3/src`

`make`

`make test`


Run Primer3
-----------

`./primer3_core ../example`


Run Primer3 in the browser
--------------------------
[Primer3 and Amplicon3 for JavaScript](wasm/README.md) explains how to build
Primer3 as a WebAssembly module and how to use it in a web page. The page then
needs no server for the calculation.


Read the complete Primer3 manual
--------------------------------
[Primer3 Manual](http://primer3.org/manual.html)

or see /src/primer3_manual.htm


Adapt your software to a new release
------------------------------------
[Interface Changes in Primer3](interface_changes.md) lists for each release,
starting with 3.0.0, what changed for software that calls the programs or links
the library: options, tags, defaults, messages, output and functions. It is
written so that an AI can adapt your software without analyzing our source code.


Understand the source code
--------------------------
[An Introduction to Primer3 for Programmers](code_introduction.md) explains how
Primer3 works, how the source code is organized and which functions do the work.
