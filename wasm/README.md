# Primer3 and Amplicon3 for JavaScript

This directory turns Primer3 and Amplicon3 into JavaScript modules (WebAssembly). They run in the browser, so a web page needs no server for the calculation, and in Node. An object with the input tags goes in, an object with the output tags comes back:

```js
const result = primer3.run({ SEQUENCE_TEMPLATE: template, PRIMER_PRODUCT_SIZE_RANGE: '75-150' });

result.PRIMER_LEFT_0_SEQUENCE   // 'TGGTGAAGCCTCAGGTAGTG'
result.PRIMER_LEFT_0_TM         // 59.023359353304784
```

## Build

The compiler is [Emscripten](https://emscripten.org), tested with version 7.0.5. Install it once, in any directory (1.6 GB on disk):

```sh
git clone https://github.com/emscripten-core/emsdk.git
cd emsdk
./emsdk install 7.0.5
./emsdk activate 7.0.5
```

Then build the modules:

```sh
source <path of emsdk>/emsdk_env.sh   # in every new terminal
cd wasm
make                                  # the same as "make wasm" in src/
```

`make` creates two directories, which are not in git:

| Directory | Content |
|---|---|
| `dist/` | The finished modules, two files each: `primer3.mjs` and `primer3.wasm`, `amplicon3.mjs` and `amplicon3.wasm` |
| `build/` | The object files. Only `make` needs them |

`make test` compares the modules with `primer3_core` and `amplicon3_core`, which must be built first with `make` in `src/`. It needs Node 20.11 or newer and takes about 30 seconds. `make clean` deletes `dist/` and `build/`.

## Use in a web page

1. Copy both files of the module from `dist/` into one directory of the web site, here `primer3/`.

2. Put this file next to them, as `primer3/primer3_worker.mjs`. A calculation can take seconds. In a Web Worker it runs in the background, and the page still responds:

   ```js
   import createPrimer3 from './primer3.mjs';

   const primer3 = createPrimer3();   // a promise, loads primer3.wasm

   onmessage = async (event) => {
     postMessage((await primer3).run(event.data));
   };
   ```

3. The page sends the tags to the worker and gets the result, both as objects:

   ```html
   <!DOCTYPE html>
   <meta charset="utf-8">
   <title>Primer3</title>
   <pre id="result"></pre>
   <script type="module">
     const worker = new Worker('primer3/primer3_worker.mjs', { type: 'module' });

     worker.onmessage = (event) => {
       const result = event.data;
       document.getElementById('result').textContent = JSON.stringify(result, null, 2);
     };

     worker.postMessage({
       SEQUENCE_TEMPLATE: 'TATTGGTGAAGCCTCAGGTAGTGCAGAATATGAAACTTCAGGATCCAGTGGGCATGCTACTGGTAGTGCTGCCGGCCTTACAGGCATTATGGTGGCAAAGTCGACAGAGTTTA',
       PRIMER_PRODUCT_SIZE_RANGE: '75-150'
     });
   </script>
   ```

4. Open the page through a web server, not as a file. For a first test, `python3 -m http.server` in the directory of the page is enough; the address is then `http://localhost:8000/`.

What else to know:

- The worker answers the requests in their order. `worker.terminate()` stops a calculation that takes too long; start a new worker afterwards.
- The web server must send `.mjs` files as `text/javascript`, otherwise the browser refuses them. `.wasm` files should come as `application/wasm`, which loads them faster.
- If the site has a Content-Security-Policy, its `script-src` needs `'wasm-unsafe-eval'`.
- The modules need at least Chrome 95, Firefox 114 or Safari 15.4. They are tested with Chrome 159 and Firefox 161.
- A bundler such as Parcel should not process the files. Copy them unchanged into its output directory and start the worker with `new Worker(new URL('primer3/primer3_worker.mjs', document.baseURI), { type: 'module' })`.

In Node, import the module from `dist/`; a worker is not necessary:

```js
import createPrimer3 from './dist/primer3.mjs';

const primer3 = await createPrimer3();
```

## Primer3

| Call | Result |
|---|---|
| `primer3.run(tags)` | The output tags, each value in its type |
| `primer3.runText(tags)` | The output tags, all values as strings, as `primer3_core` prints them |
| `primer3.version()` | The release |

| Tag | `run()` | `runText()` |
|---|---|---|
| `PRIMER_PAIR_NUM_RETURNED` | `5` | `'5'` |
| `PRIMER_LEFT_0` | `[3, 20]` | `'3,20'` |
| `PRIMER_LEFT_0_TM` | `59.023359353304784` | `'59.023'` |
| `PRIMER_LEFT_0_LIBRARY_MISPRIMING` | `[32.5, 'ALU*2.5']` | `'32.50, ALU*2.5'` |

- Tags and values are those of the manual (`src/primer3_manual.htm`). A value is a string, a number or a boolean (`true` is 1, `false` is 0); `undefined` and `null` mean that the tag is not set. Positions and ranges are strings, for example `SEQUENCE_TARGET: '37,21'`.
- Remove spaces and line breaks from a sequence. Each of them counts as an unknown base.
- An error is in `PRIMER_ERROR`, a warning in `PRIMER_WARNING`. Unknown tags are errors.
- Every call starts with the default settings; nothing is left from earlier calls.
- `primer3_core` also prints the input. `{ ...tags, ...primer3.runText(tags) }` is an object with both.
- A mispriming library can be a list of names and sequences: `PRIMER_MISPRIMING_LIBRARY: [['ALU*2.5', 'GGCCGGGCGC...'], ['LINE', 'GGGGGAGGAG...']]`.
- The module cannot read files. A file that a tag names must be written into its file system first, which is in memory:

  ```js
  const answer = await fetch('humrep_and_simple.txt');
  primer3.FS.writeFile('/humrep_and_simple.txt', await answer.text());

  const result = primer3.run({ ...tags, PRIMER_MISPRIMING_LIBRARY: '/humrep_and_simple.txt' });
  ```

- A module can use up to 2 GB of memory. That is too little for masking with the full 16-mer list of a mammalian genome.

## Amplicon3

```js
import createAmplicon3 from './amplicon3.mjs';

const amplicon3 = await createAmplicon3();
const result = amplicon3.run({ sequence: 'TATTGGTGAA...', mv: 50, dv: 1.5 });

result.AMPLICON_MELTPOINTS         // [86.5]
result.AMPLICON_TEMPERATURES       // [60, 60.1, ..., 100]
result.AMPLICON_MELT_CURVE         // a number for each temperature
result.AMPLICON_DERIVATIVE_CURVE   // a number for each temperature
```

The options are numbers with the names and defaults of `amplicon3_core`, without the `-`: `mv`, `dv`, `n`, `dmso`, `dmso_fact`, `formamid`, `fs`, `tp`, `sc` and `mf`. `amplicon3_core --help` explains them. The result has the tags that `amplicon3_core` prints with `-o 2`; with `mf: 0` it has no curves. An error is in `AMPLICON_ERROR`.

## License

The module `primer3` is under GPL 2 or later. `amplicon3` is a module of its own because it is under GPL 3 or later.
