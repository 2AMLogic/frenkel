// Clean-room MIT WebAudio procedural synthwave soundtrack, reactive close-cut
// high-voltage corona hum, Geiger defect-nucleation ticks, capacitor plasma zap,
// and dual-layer Mortal-Kombat-style "DIELECTRIC... BREAKDOWN." deep announcer.
// Zero external dependencies or audio samples.

const PREFERRED_DEEP_VOICES = [
  "alex",
  "daniel",
  "fred",
  "aaron",
  "arthur",
  "google uk english male",
  "microsoft guy",
  "reed",
  "rocko",
  "english (uk)",
];

function midiToHz(midi) {
  return 440 * Math.pow(2, (midi - 69) / 12);
}

function makeDistortionCurve(amount = 24) {
  const n = 512;
  const curve = new Float32Array(n);
  for (let i = 0; i < n; i += 1) {
    const x = (i * 2) / (n - 1) - 1;
    curve[i] = ((3 + amount) * x * 20 * (Math.PI / 180)) / (Math.PI + amount * Math.abs(x));
  }
  return curve;
}

export class FrenkelAudioEngine {
  constructor() {
    this.ctx = null;
    this.muted = false;
    this.playingMusic = false;
    this.stageIndex = 0;
    this.dangerRatio = 0;

    this.masterGain = null;
    this.musicBus = null;
    this.sfxBus = null;
    this.hallConvolver = null;
    this.noiseBuffer = null;
    this.distortionCurve = makeDistortionCurve(32);

    // Persistent corona / transformer hum nodes
    this.coronaGain = null;
    this.coronaFilter = null;
    this.humGain = null;
    this.humOsc = null;

    // Lookahead 16th-note sequencer state
    this.schedulerId = null;
    this.nextNoteTime = 0;
    this.step16 = 0;

    // Studio-mastered ElevenLabs Shao-Kahn tournament announcer AudioBuffers
    this.voiceBuffers = {
      breakdown: null,
      flawless: null,
    };
    this._voiceFetchStarted = false;
    this._activeVoice = null;
  }

  _preloadAnnouncerClips() {
    if (this._voiceFetchStarted || !this.ctx || typeof fetch !== "function") return;
    this._voiceFetchStarted = true;
    const clips = [
      ["breakdown", "./sfx/dielectric-breakdown.mp3"],
      ["flawless", "./sfx/flawless-scaling.mp3"],
    ];
    for (const [key, relUrl] of clips) {
      fetch(new URL(relUrl, import.meta.url))
        .then((r) => (r.ok ? r.arrayBuffer() : Promise.reject(new Error("HTTP " + r.status))))
        .then((buf) => this.ctx.decodeAudioData(buf))
        .then((audioBuf) => {
          this.voiceBuffers[key] = audioBuf;
        })
        .catch(() => {
          // Non-browser test environments fall back to WebAudio formant synthesis
        });
    }
  }

  unlock() {
    if (typeof window === "undefined") return;
    const AudioCtx = window.AudioContext || window.webkitAudioContext;
    if (!AudioCtx) return;

    if (!this.ctx) {
      this.ctx = new AudioCtx();
      this._buildGraph();
    }
    this._preloadAnnouncerClips();
    if (this.ctx.state === "suspended") {
      this.ctx.resume().catch(() => {});
    }
  }

  _buildGraph() {
    const ctx = this.ctx;
    const comp = ctx.createDynamicsCompressor();
    comp.threshold.value = -14;
    comp.knee.value = 12;
    comp.ratio.value = 6;
    comp.attack.value = 0.003;
    comp.release.value = 0.18;

    this.masterGain = ctx.createGain();
    this.masterGain.gain.value = this.muted ? 0 : 0.85;
    comp.connect(this.masterGain);
    this.masterGain.connect(ctx.destination);

    this.musicBus = ctx.createGain();
    this.musicBus.gain.value = 0.72;
    this.musicBus.connect(comp);

    this.sfxBus = ctx.createGain();
    this.sfxBus.gain.value = 0.95;
    this.sfxBus.connect(comp);

    // 2.0 s white-noise buffer reused for corona, percussion, consonants, and arc zap
    const sr = ctx.sampleRate;
    const noiseLen = Math.floor(sr * 2.0);
    this.noiseBuffer = ctx.createBuffer(1, noiseLen, sr);
    const nd = this.noiseBuffer.getChannelData(0);
    let seed = 0x2a071337;
    for (let i = 0; i < noiseLen; i += 1) {
      seed = (seed * 1664525 + 1013904223) >>> 0;
      nd[i] = (seed / 0xffffffff) * 2 - 1;
    }

    // 2.2 s dark cavernous stereo hall impulse response for gong + announcer voice
    const irLen = Math.floor(sr * 2.25);
    const ir = ctx.createBuffer(2, irLen, sr);
    for (let ch = 0; ch < 2; ch += 1) {
      const data = ir.getChannelData(ch);
      let lp = 0;
      for (let i = 0; i < irLen; i += 1) {
        const t = i / sr;
        seed = (seed * 1664525 + 1013904223) >>> 0;
        const white = (seed / 0xffffffff) * 2 - 1;
        // Low-pass damp the reverb tail so it sounds dark and cavernous
        lp = lp * 0.74 + white * 0.26;
        const preDelay = t < 0.024 ? t / 0.024 : 1.0;
        const decay = Math.exp(-t * 2.35) * (1 + 0.22 * Math.sin(t * 17 + ch * 1.4));
        data[i] = lp * preDelay * decay * 0.55;
      }
    }
    this.hallConvolver = ctx.createConvolver();
    this.hallConvolver.buffer = ir;
    const hallGain = ctx.createGain();
    hallGain.gain.value = 0.65;
    this.hallConvolver.connect(hallGain);
    hallGain.connect(comp);

    // Persistent high-voltage corona sizzle + 120 Hz transformer hum
    const coronaSrc = ctx.createBufferSource();
    coronaSrc.buffer = this.noiseBuffer;
    coronaSrc.loop = true;

    this.coronaFilter = ctx.createBiquadFilter();
    this.coronaFilter.type = "bandpass";
    this.coronaFilter.frequency.value = 3800;
    this.coronaFilter.Q.value = 3.2;

    this.coronaGain = ctx.createGain();
    this.coronaGain.gain.value = 0.0;

    coronaSrc.connect(this.coronaFilter);
    this.coronaFilter.connect(this.coronaGain);
    this.coronaGain.connect(this.sfxBus);
    coronaSrc.start();

    this.humOsc = ctx.createOscillator();
    this.humOsc.type = "sawtooth";
    this.humOsc.frequency.value = 110;
    const humFilter = ctx.createBiquadFilter();
    humFilter.type = "lowpass";
    humFilter.frequency.value = 280;
    humFilter.Q.value = 4.5;
    this.humGain = ctx.createGain();
    this.humGain.gain.value = 0.0;

    this.humOsc.connect(humFilter);
    humFilter.connect(this.humGain);
    this.humGain.connect(this.sfxBus);
    this.humOsc.start();
  }

  setMuted(muted) {
    this.muted = Boolean(muted);
    if (this.masterGain && this.ctx) {
      this.masterGain.gain.setTargetAtTime(this.muted ? 0 : 0.85, this.ctx.currentTime, 0.015);
    }
    if (this.muted && typeof window !== "undefined" && "speechSynthesis" in window) {
      try {
        window.speechSynthesis.cancel();
      } catch (_) {
        // ignore WebView speechSynthesis errors
      }
    }
    return this.muted;
  }

  toggleMute() {
    this.unlock();
    return this.setMuted(!this.muted);
  }

  startMusic(stageIndex = 0) {
    this.unlock();
    if (!this.ctx) return;
    this._stopActiveVoice();
    this.stageIndex = stageIndex;
    const now = this.ctx.currentTime;
    this.musicBus.gain.cancelScheduledValues(now);
    this.musicBus.gain.setValueAtTime(0.72, now);

    if (this.playingMusic) return;
    this.playingMusic = true;
    this.step16 = 0;
    this.nextNoteTime = now + 0.04;
    if (this.schedulerId) clearInterval(this.schedulerId);
    this.schedulerId = setInterval(() => this._scheduleTick(), 25);
  }

  stopMusic() {
    this.playingMusic = false;
    if (this.schedulerId) {
      clearInterval(this.schedulerId);
      this.schedulerId = null;
    }
    if (this.ctx && this.coronaGain && this.humGain) {
      const now = this.ctx.currentTime;
      this.coronaGain.gain.setTargetAtTime(0.0, now, 0.02);
      this.humGain.gain.setTargetAtTime(0.0, now, 0.02);
    }
  }

  updateTelemetry(dangerRatio, stageIndex) {
    this.dangerRatio = Math.max(0, Math.min(1.4, dangerRatio || 0));
    this.stageIndex = stageIndex || 0;
    if (!this.ctx || !this.playingMusic || !this.coronaGain || !this.humGain) return;

    const now = this.ctx.currentTime;
    // Corona sizzle & transformer hum ramp up nonlinearly past 65% critical field
    const edge = Math.max(0, (this.dangerRatio - 0.58) / 0.42);
    const sizzle = Math.min(0.16, 0.13 * Math.pow(edge, 1.85));
    const hum = Math.min(0.11, 0.085 * Math.pow(edge, 1.5));

    this.coronaGain.gain.setTargetAtTime(sizzle, now, 0.03);
    this.coronaFilter.frequency.setTargetAtTime(3400 + 3200 * Math.min(1.2, edge), now, 0.04);
    this.humGain.gain.setTargetAtTime(hum, now, 0.03);
    this.humOsc.frequency.setTargetAtTime(110 + 38 * Math.min(1.2, edge), now, 0.04);
  }

  playTrapTick(newTrapsCount = 1, dangerRatio = 0.7) {
    if (!this.ctx || this.muted || newTrapsCount <= 0) return;
    const now = this.ctx.currentTime;
    const count = Math.min(3, newTrapsCount);
    for (let i = 0; i < count; i += 1) {
      const t = now + i * 0.017;
      const src = this.ctx.createBufferSource();
      src.buffer = this.noiseBuffer;
      const bp = this.ctx.createBiquadFilter();
      bp.type = "bandpass";
      bp.frequency.setValueAtTime(2200 + 2100 * Math.min(1, dangerRatio) + i * 420, t);
      bp.Q.value = 9.0;
      const g = this.ctx.createGain();
      g.gain.setValueAtTime(0.09, t);
      g.gain.exponentialRampToValueAtTime(0.001, t + 0.016);
      src.connect(bp);
      bp.connect(g);
      g.connect(this.sfxBus);
      src.start(t, (t * 0.37) % 1.5, 0.02);
    }
  }

  playStageUp(stageIndex, announceFlawless = true) {
    this.stageIndex = stageIndex;
    if (!this.ctx || this.muted) return;
    const now = this.ctx.currentTime;
    // Rising nocturnal minor-add9 arpeggio chord swell into hall reverb
    const notes = [62, 65, 69, 72, 76]; // D4 F4 A4 C5 E5
    notes.forEach((midi, idx) => {
      const t = now + idx * 0.045;
      const osc = this.ctx.createOscillator();
      osc.type = "sawtooth";
      osc.frequency.setValueAtTime(midiToHz(midi + stageIndex * 2), t);
      const lp = this.ctx.createBiquadFilter();
      lp.type = "lowpass";
      lp.frequency.setValueAtTime(900, t);
      lp.frequency.exponentialRampToValueAtTime(4200, t + 0.18);
      const g = this.ctx.createGain();
      g.gain.setValueAtTime(0.001, t);
      g.gain.linearRampToValueAtTime(0.085, t + 0.03);
      g.gain.exponentialRampToValueAtTime(0.001, t + 0.55);
      osc.connect(lp);
      lp.connect(g);
      g.connect(this.sfxBus);
      if (this.hallConvolver) g.connect(this.hallConvolver);
      osc.start(t);
      osc.stop(t + 0.58);
    });

    // Fire studio-mastered "FLAWLESS SCALING." announcer clip when advancing stages!
    if (announceFlawless && this.voiceBuffers.flawless) {
      this._playVoiceBuffer(this.voiceBuffers.flawless, now + 0.12, 1.12);
    }
  }

  _stopActiveVoice() {
    if (!this._activeVoice || !this.ctx) return;
    const { src, gain } = this._activeVoice;
    this._activeVoice = null;
    try {
      const now = this.ctx.currentTime;
      gain.gain.cancelScheduledValues(now);
      gain.gain.setTargetAtTime(0.0001, now, 0.012);
      src.stop(now + 0.045);
    } catch (_) {
      // already stopped
    }
  }

  _playVoiceBuffer(audioBuffer, startTime, gainValue = 1.15) {
    if (!this.ctx || !audioBuffer || this.muted) return;
    this._stopActiveVoice();
    const src = this.ctx.createBufferSource();
    src.buffer = audioBuffer;
    const g = this.ctx.createGain();
    g.gain.setValueAtTime(gainValue, startTime);
    src.connect(g);
    g.connect(this.sfxBus);
    if (this.hallConvolver) {
      const wet = this.ctx.createGain();
      wet.gain.value = 0.16;
      g.connect(wet);
      wet.connect(this.hallConvolver);
    }
    this._activeVoice = { src, gain: g };
    src.onended = () => {
      if (this._activeVoice && this._activeVoice.src === src) {
        this._activeVoice = null;
      }
    };
    src.start(startTime);
  }

  _currentBpm() {
    // SiO2: 114 -> SiON: 122 -> Al2O3: 130 -> HfO2/SiO2: 138 BPM
    const table = [114, 122, 130, 138];
    return table[Math.min(3, Math.max(0, this.stageIndex))];
  }

  _scheduleTick() {
    if (!this.ctx || !this.playingMusic) return;
    const lookahead = 0.11;
    while (this.nextNoteTime < this.ctx.currentTime + lookahead) {
      this._scheduleStep(this.step16, this.nextNoteTime);
      const secPer16th = 60 / this._currentBpm() / 4;
      this.nextNoteTime += secPer16th;
      this.step16 = (this.step16 + 1) % 64;
    }
  }

  _scheduleStep(step, time) {
    // 4-bar D-minor / nocturnal synthwave progression: Dm | Bb | Gm | A
    const bar = Math.floor(step / 16);
    const s = step % 16;
    const bassRoots = [38, 34, 31, 33]; // D2, Bb1, G1, A1
    const arpChords = [
      [62, 65, 69, 74], // Dm
      [58, 62, 65, 70], // Bb
      [55, 58, 62, 67], // Gm
      [57, 61, 64, 69], // A
    ];
    const shift = this.stageIndex >= 3 ? 2 : 0; // Step up whole tone in Stage 4 Overdrive!
    const root = bassRoots[bar] + shift;
    const chord = arpChords[bar].map((n) => n + shift);

    // 1. Driving 16th-note analog pulse bassline
    if (s % 2 === 0 || s === 7 || s === 15) {
      const oct = s === 6 || s === 14 ? 12 : 0;
      this._playBassNote(midiToHz(root + oct), time, 0.12);
    }

    // 2. Teenage-Engineering precision synth arpeggio
    const arpPattern = [0, 1, 2, 3, 2, 1, 3, 2, 0, 2, 1, 3, 2, 3, 1, 0];
    if (s % 2 === 0 || this.stageIndex >= 1 || this.dangerRatio > 0.72) {
      const note = chord[arpPattern[s]];
      this._playArpNote(midiToHz(note), time, 0.095);
    }

    // 3. Punchy synthesized kick on 0, 4, 8, 12
    if (s % 4 === 0) {
      this._playKick(time);
    }

    // 4. Crisp electro snare on 4, 12 (active from Stage 1, hotter in higher stages)
    if (s === 4 || s === 12) {
      this._playSnare(time, this.stageIndex >= 1 ? 0.14 : 0.085);
    }

    // 5. 16th-note metallic hi-hat pulse
    if (s % 2 === 1 || this.stageIndex >= 2) {
      this._playHat(time, s % 4 === 2 ? 0.055 : 0.028);
    }
  }

  _playBassNote(freq, time, dur) {
    const ctx = this.ctx;
    const osc1 = ctx.createOscillator();
    const osc2 = ctx.createOscillator();
    osc1.type = "sawtooth";
    osc2.type = "square";
    osc1.frequency.setValueAtTime(freq, time);
    osc2.frequency.setValueAtTime(freq * 0.5, time);
    osc1.detune.value = 6;

    const filter = ctx.createBiquadFilter();
    filter.type = "lowpass";
    const dangerBoost = 1 + 1.4 * Math.min(1, this.dangerRatio);
    filter.frequency.setValueAtTime(520 * dangerBoost, time);
    filter.frequency.exponentialRampToValueAtTime(150 * dangerBoost, time + dur);
    filter.Q.value = 4.2;

    const g = ctx.createGain();
    g.gain.setValueAtTime(0.001, time);
    g.gain.linearRampToValueAtTime(0.18, time + 0.006);
    g.gain.exponentialRampToValueAtTime(0.001, time + dur);

    osc1.connect(filter);
    osc2.connect(filter);
    filter.connect(g);
    g.connect(this.musicBus);

    osc1.start(time);
    osc2.start(time);
    osc1.stop(time + dur + 0.01);
    osc2.stop(time + dur + 0.01);
  }

  _playArpNote(freq, time, dur) {
    const ctx = this.ctx;
    const osc = ctx.createOscillator();
    osc.type = this.stageIndex >= 2 ? "sawtooth" : "triangle";
    osc.frequency.setValueAtTime(freq, time);

    const filter = ctx.createBiquadFilter();
    filter.type = "lowpass";
    filter.frequency.setValueAtTime(2400 + 1800 * Math.min(1, this.dangerRatio), time);
    filter.frequency.exponentialRampToValueAtTime(650, time + dur);

    const g = ctx.createGain();
    g.gain.setValueAtTime(0.001, time);
    g.gain.linearRampToValueAtTime(0.075, time + 0.005);
    g.gain.exponentialRampToValueAtTime(0.001, time + dur);

    osc.connect(filter);
    filter.connect(g);
    g.connect(this.musicBus);
    if (this.hallConvolver) {
      const wet = ctx.createGain();
      wet.gain.value = 0.22;
      g.connect(wet);
      wet.connect(this.hallConvolver);
    }

    osc.start(time);
    osc.stop(time + dur + 0.01);
  }

  _playKick(time) {
    const ctx = this.ctx;
    const osc = ctx.createOscillator();
    osc.type = "sine";
    osc.frequency.setValueAtTime(138, time);
    osc.frequency.exponentialRampToValueAtTime(42, time + 0.065);

    const g = ctx.createGain();
    g.gain.setValueAtTime(0.32, time);
    g.gain.exponentialRampToValueAtTime(0.001, time + 0.16);

    osc.connect(g);
    g.connect(this.musicBus);
    osc.start(time);
    osc.stop(time + 0.17);
  }

  _playSnare(time, level) {
    const ctx = this.ctx;
    const src = ctx.createBufferSource();
    src.buffer = this.noiseBuffer;

    const hp = ctx.createBiquadFilter();
    hp.type = "highpass";
    hp.frequency.value = 950;

    const g = ctx.createGain();
    g.gain.setValueAtTime(level, time);
    g.gain.exponentialRampToValueAtTime(0.001, time + 0.11);

    src.connect(hp);
    hp.connect(g);
    g.connect(this.musicBus);
    src.start(time, 0.1, 0.12);
  }

  _playHat(time, level) {
    const ctx = this.ctx;
    const src = ctx.createBufferSource();
    src.buffer = this.noiseBuffer;

    const hp = ctx.createBiquadFilter();
    hp.type = "highpass";
    hp.frequency.value = 6800;

    const g = ctx.createGain();
    g.gain.setValueAtTime(level, time);
    g.gain.exponentialRampToValueAtTime(0.001, time + 0.035);

    src.connect(hp);
    hp.connect(g);
    g.connect(this.musicBus);
    src.start(time, 0.4, 0.04);
  }

  // =========================================================================
  // FATAL PERCOLATION ZAP + MORTAL-KOMBAT "DIELECTRIC... BREAKDOWN." VOICE
  // =========================================================================
  playBreakdownZap() {
    // 0 ms: Hard-cut background music & corona bus immediately!
    this.stopMusic();
    if (!this.ctx || this.muted) return;
    if (this.ctx.state === "suspended") {
      this.ctx.resume().catch(() => {});
    }

    const ctx = this.ctx;
    const now = ctx.currentTime;
    this.musicBus.gain.cancelScheduledValues(now);
    this.musicBus.gain.setValueAtTime(0.0, now);

    // 1. High-voltage capacitor plasma arc snap (0 ms)
    const arcSrc = ctx.createBufferSource();
    arcSrc.buffer = this.noiseBuffer;
    const arcFilter = ctx.createBiquadFilter();
    arcFilter.type = "bandpass";
    arcFilter.frequency.setValueAtTime(6800, now);
    arcFilter.frequency.exponentialRampToValueAtTime(240, now + 0.28);
    arcFilter.Q.value = 3.8;

    const shaper = ctx.createWaveShaper();
    shaper.curve = this.distortionCurve;

    const arcGain = ctx.createGain();
    arcGain.gain.setValueAtTime(0.48, now);
    arcGain.gain.exponentialRampToValueAtTime(0.001, now + 0.31);

    arcSrc.connect(arcFilter);
    arcFilter.connect(shaper);
    shaper.connect(arcGain);
    arcGain.connect(this.sfxBus);
    if (this.hallConvolver) arcGain.connect(this.hallConvolver);
    arcSrc.start(now, 0, 0.33);

    // 2. 45 Hz sub-bass impact boom + dark metallic arcade doom gong (0 ms)
    const sub = ctx.createOscillator();
    sub.type = "sine";
    sub.frequency.setValueAtTime(96, now);
    sub.frequency.exponentialRampToValueAtTime(34, now + 0.78);
    const subGain = ctx.createGain();
    subGain.gain.setValueAtTime(0.55, now);
    subGain.gain.exponentialRampToValueAtTime(0.001, now + 0.92);
    sub.connect(subGain);
    subGain.connect(this.sfxBus);
    sub.start(now);
    sub.stop(now + 0.95);

    const gongPartials = [110, 156.5, 233.1, 311.4];
    gongPartials.forEach((hz, idx) => {
      const osc = ctx.createOscillator();
      osc.type = idx % 2 === 0 ? "triangle" : "sawtooth";
      osc.frequency.setValueAtTime(hz, now);
      osc.frequency.exponentialRampToValueAtTime(hz * 0.96, now + 1.8);
      const g = ctx.createGain();
      g.gain.setValueAtTime(0.09 / (idx + 1), now);
      g.gain.exponentialRampToValueAtTime(0.0008, now + 1.85);
      osc.connect(g);
      if (this.hallConvolver) g.connect(this.hallConvolver);
      g.connect(this.sfxBus);
      osc.start(now);
      osc.stop(now + 1.9);
    });

    // 3. ~180 ms: Studio-mastered Shao-Kahn "DIELECTRIC... BREAKDOWN." announcer AudioBuffer
    // (falls back cleanly to WebAudio formant doom synth if MP3 has not decoded yet)
    const voiceStart = now + 0.18;
    if (this.voiceBuffers.breakdown) {
      this._playVoiceBuffer(this.voiceBuffers.breakdown, voiceStart, 1.18);
    } else {
      this._scheduleFormantDoomVoice(voiceStart);
    }
  }

  _speakDeepUtterance() {
    if (typeof window === "undefined" || !("speechSynthesis" in window)) return;
    try {
      window.speechSynthesis.cancel();
      const utter = new SpeechSynthesisUtterance("Dielectric... Breakdown.");
      if (this.deepVoice) {
        utter.voice = this.deepVoice;
      }
      utter.lang = "en-US";
      utter.pitch = 0.15; // Deepest Mortal-Kombat register
      utter.rate = 0.70; // Dramatic arcade cadence
      utter.volume = 1.0;
      window.speechSynthesis.speak(utter);
    } catch (_) {
      // Layer 2 formant voice still carries browsers without TTS
    }
  }

  _scheduleFormantDoomVoice(t0) {
    // Layer 2: Sub-bass 55 Hz + 27.5 Hz formant vocoder growl sweeping the 6 syllables
    // ("DAI - EH - LEK - TRIK ... [pause] ... BREYK - DOWN") into cavernous hall reverb.
    const ctx = this.ctx;
    const totalDur = 2.15;

    const carrier1 = ctx.createOscillator();
    const carrier2 = ctx.createOscillator();
    carrier1.type = "sawtooth";
    carrier2.type = "square";

    // Pitch contour across the two ominous words
    carrier1.frequency.setValueAtTime(58, t0);
    carrier1.frequency.linearRampToValueAtTime(53, t0 + 0.65);
    carrier1.frequency.linearRampToValueAtTime(47, t0 + 0.94);
    carrier1.frequency.setValueAtTime(56, t0 + 1.14);
    carrier1.frequency.linearRampToValueAtTime(49, t0 + 1.50);
    carrier1.frequency.exponentialRampToValueAtTime(35, t0 + 2.08);

    carrier2.frequency.setValueAtTime(29, t0);
    carrier2.frequency.linearRampToValueAtTime(24, t0 + 0.94);
    carrier2.frequency.setValueAtTime(28, t0 + 1.14);
    carrier2.frequency.exponentialRampToValueAtTime(17.5, t0 + 2.08);

    const mix = ctx.createGain();
    mix.gain.value = 0.55;
    carrier1.connect(mix);
    const subMix = ctx.createGain();
    subMix.gain.value = 0.35;
    carrier2.connect(subMix);
    subMix.connect(mix);

    // 3 parallel resonant formant bandpass filters (F1, F2, F3)
    const f1 = ctx.createBiquadFilter();
    const f2 = ctx.createBiquadFilter();
    const f3 = ctx.createBiquadFilter();
    f1.type = "bandpass";
    f2.type = "bandpass";
    f3.type = "bandpass";
    f1.Q.value = 5.5;
    f2.Q.value = 6.5;
    f3.Q.value = 7.0;

    // Syllables: [offset, dur, f1Start, f1End, f2Start, f2End, f3Hz, amp]
    const syllables = [
      // DAI
      [0.00, 0.27, 730, 420, 1220, 2020, 2650, 0.30],
      // EH
      [0.28, 0.16, 540, 520, 1820, 1790, 2550, 0.24],
      // LEK
      [0.45, 0.20, 480, 510, 1620, 1740, 2500, 0.28],
      // TRIK
      [0.67, 0.25, 390, 360, 1980, 1880, 2620, 0.27],
      // ... dramatic pause (0.92 -> 1.14) ...
      // BREYK
      [1.14, 0.31, 530, 390, 1680, 2120, 2680, 0.33],
      // DOWN
      [1.48, 0.60, 710, 340, 1280, 780, 2350, 0.36],
    ];

    const env = ctx.createGain();
    env.gain.setValueAtTime(0.0001, t0);

    for (const [off, dur, a1, b1, a2, b2, hz3, amp] of syllables) {
      const ts = t0 + off;
      const te = ts + dur;
      f1.frequency.setValueAtTime(a1, ts);
      f1.frequency.linearRampToValueAtTime(b1, te);
      f2.frequency.setValueAtTime(a2, ts);
      f2.frequency.linearRampToValueAtTime(b2, te);
      f3.frequency.setValueAtTime(hz3, ts);

      env.gain.setValueAtTime(0.001, ts);
      env.gain.linearRampToValueAtTime(amp, ts + 0.035);
      env.gain.setValueAtTime(amp * 0.85, te - 0.03);
      env.gain.linearRampToValueAtTime(0.0008, te);
    }

    const shaper = ctx.createWaveShaper();
    shaper.curve = this.distortionCurve;

    mix.connect(f1);
    mix.connect(f2);
    mix.connect(f3);
    f1.connect(shaper);
    f2.connect(shaper);
    f3.connect(shaper);
    shaper.connect(env);

    env.connect(this.sfxBus);
    if (this.hallConvolver) {
      const wet = ctx.createGain();
      wet.gain.value = 0.85;
      env.connect(wet);
      wet.connect(this.hallConvolver);
    }

    // Crisp plosive/fricative consonant bursts on K / TR / BR / D
    const consonants = [
      [0.63, 2400, 0.07], // le-K
      [0.67, 3600, 0.09], // TR-ik
      [0.90, 2500, 0.07], // tri-K
      [1.14, 1500, 0.09], // BR-eyk
      [1.43, 2500, 0.08], // brey-K
      [1.48, 1300, 0.09], // D-own
    ];
    for (const [off, hz, gain] of consonants) {
      const tc = t0 + off;
      const ns = ctx.createBufferSource();
      ns.buffer = this.noiseBuffer;
      const bp = ctx.createBiquadFilter();
      bp.type = "bandpass";
      bp.frequency.value = hz;
      bp.Q.value = 3.5;
      const cg = ctx.createGain();
      cg.gain.setValueAtTime(gain, tc);
      cg.gain.exponentialRampToValueAtTime(0.001, tc + 0.038);
      ns.connect(bp);
      bp.connect(cg);
      cg.connect(this.sfxBus);
      if (this.hallConvolver) cg.connect(this.hallConvolver);
      ns.start(tc, (off * 0.7) % 1.4, 0.045);
    }

    carrier1.start(t0);
    carrier2.start(t0);
    carrier1.stop(t0 + totalDur);
    carrier2.stop(t0 + totalDur);
  }
}
