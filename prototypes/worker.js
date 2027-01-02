"use strict";
let api;

async function load() {
  const response = await fetch("experiment.wasm");
  if (!response.ok) throw Error("Could not load the experiment");
  const {instance} = await WebAssembly.instantiate(await response.arrayBuffer());
  api = instance.exports;
}

function solve(args, mode) {
  api.compute(...args, mode);
  return [0, 1, 2, 3].map(i => Number(api.field(i)));
}

self.onmessage = async ({data: {args}}) => {
  try {
    if (!api) await load();
    const answers = [solve(args, 0), solve(args, 1)];
    if (args[0] < 2) {
      answers.push(solve(args, 2));
      if (String(answers[0]) !== String(answers[1])) throw Error("Rank selection disagreed with sorting");
    }
    if (args[0] === 3 && (answers[0][0] !== answers[1][0] || answers[0][2] !== answers[1][2]))
      throw Error("Duel streams diverged");
    const samples = [[], []];
    for (let r=0; r<5; r++) {
      for (const side of [r%2, 1-r%2]) {
        let out, calls=0;
        const start = performance.now();
        do {
          out = solve(args, side);
          calls++;
        } while (performance.now()-start < 12);
        const elapsed = performance.now()-start;
        if (String(out) !== String(answers[side])) throw Error("Replay mismatch");
        samples[side].push(elapsed / calls);
      }
    }
    self.postMessage({answers, samples});
  } catch (error) {
    self.postMessage({error: error.message});
  }
};
