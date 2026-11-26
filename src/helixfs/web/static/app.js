(() => {
  "use strict";

  const I18N = {
    en: {
      subtitle: "Bio-Constrained DNA Data Storage Codec & Wet-Lab Aging Simulator",
      pill_trit: "Goldman Rotating-Trit",
      pill_hp: "0 Homopolymers",
      pill_gf2: "GF(2) XOR Fountain",
      studio_title: "DNA Oligo Synthesis Studio",
      studio_desc: "Encode UTF-8 text or bioinformatics records into wet-lab synthesizable, homopolymer-free oligonucleotide pools with biological nonce screening.",
      btn_download_fasta: "Download FASTA",
      btn_encode: "Synthesize DNA Pool",
      payload_label: "Digital Payload (Text / JSON / UTF-8)",
      presets_label: "Bio Presets:",
      redundancy_label: "XOR Parity Redundancy",
      chunk_label: "Droplet Payload Size",
      base_legend: "Nucleotide Code:",
      kpi_oligos: "Synthesized Oligos",
      kpi_density: "Coding Density",
      kpi_gc: "Mean GC Content",
      kpi_hp: "Max Homopolymer",
      kpi_hp_sub: "Zero repeats in body",
      kpi_score: "Synthesis Readiness",
      pool_viz_title: "Synthesized DNA Oligo Pool Visualizer",
      pool_viz_hint: "Hover or click any strand to inspect exact 5'→3' DNA bases, restriction enzyme scan, and hairpin secondary structure.",
      qc_sandbox_title: "Custom Oligo Wet-Lab QC Bench (Test Homopolymers, EcoRI & Hairpins)",
      btn_qc_bad: "Load Defective Sample",
      btn_qc_run: "Analyze QC",
      sim_title: "Wet-Lab Time Machine & Sequencing Simulator",
      sim_desc: "Subject your synthesized DNA pool to centuries of Arrhenius depurination decay, PCR amplification bias, and Illumina or Nanopore sequencing errors — then test consensus & XOR erasure recovery.",
      btn_simulate: "Run Wet-Lab Simulation",
      scenarios_label: "Archival Scenarios:",
      sc_fresh: "Fresh Lab (0 yr)",
      sc_century: "Century Vault (150 yr @ 20°C)",
      sc_millennium: "Millennium Cold (1000 yr @ 4°C, Nanopore)",
      sc_heat: "Tropical Stress (55 yr @ 37°C)",
      sc_cryo: "Cryo Freezer (1000 yr @ -20°C)",
      years_label: "Storage Duration",
      temp_label: "Storage Temperature",
      platform_label: "Sequencing Platform",
      plat_note_illumina: "Substitution-dominated high-accuracy short reads",
      plat_note_nanopore: "Substitutions + insertions/deletions repaired via banded MSA",
      cov_label: "Sequencing Coverage Depth",
      seed_label: "Seed",
      btn_rand_seed: "Randomize",
      sim_viz_title: "Live Aging, Sequencing & XOR Fountain Recovery Stream",
      sim_viz_hint: "Animated wet-lab pool fate: crimson strands dropped during aging; glowing teal arcs show XOR parity oligos mathematically reconstructing missing data strands.",
      leg_intact: "Intact / Repaired",
      leg_parity_rec: "Parity-Recovered",
      leg_parity: "Parity Strand",
      leg_dropped: "Dropped / Lost",
      sim_kpi_hl: "Arrhenius Half-Life (t½)",
      sim_kpi_surv: "Surviving Oligos",
      sim_kpi_reads: "Sequenced Reads",
      sim_kpi_corr: "Corrupted Bases",
      sim_kpi_corr_sub: "Deamination + Seq errors",
      sim_kpi_rep: "Consensus-Repaired",
      sim_kpi_par: "Parity-Recovered Oligos",
      crc_exp: "Expected CRC-32",
      crc_act: "Recovered CRC-32",
      recovered_label: "Recovered Digital Payload:",
      footer_note: "Zero-dependency Python 3.10+ Bioinformatics Laboratory · MIT License © 2026 Muhammed Emir Esti",
      verdict_pass_title: "BIT-EXACT RECOVERY VERIFIED — CRC-32 MATCH",
      verdict_pass_sub: "Consensus voting & GF(2) XOR erasure decoding restored 100% of the original payload.",
      verdict_fail_title: "RECOVERY FAILED — ERASURE THRESHOLD EXCEEDED",
      verdict_fail_sub: "DNA depurination dropped too many strands for the current redundancy level. Increase XOR parity or lower storage temperature.",
      yr_unit: "yr",
      data_tag: "DATA",
      parity_tag: "PARITY",
      pass_tag: "PASS",
      warn_tag: "WARN",
      enzymes_none: "0 restriction sites",
      hairpins_none: "0 hairpins",
      status_intact: "INTACT",
      status_repaired: "CONSENSUS REPAIRED",
      status_parity_recovered: "PARITY RECOVERED",
      status_lost: "LOST / ERASED",
      status_parity_used: "XOR ACTIVE",
      status_parity_standby: "XOR STANDBY",
      status_dropped: "DROPPED",
      status_corrupted: "CORRUPTED",
    },
    tr: {
      subtitle: "Biyo-Kısıtlı DNA Veri Depolama Kodeği ve Islak-Lab Yaşlanma Simülatörü",
      pill_trit: "Goldman Üçlü Rotasyon",
      pill_hp: "0 Homopolimer",
      pill_gf2: "GF(2) XOR Çeşme Kodu",
      studio_title: "DNA Oligo Sentez Stüdyosu",
      studio_desc: "UTF-8 metin veya biyoinformatik kayıtlarını biyolojik nonce taramasıyla ıslak-lab sentezine hazır, homopolimersiz oligonükleotid havuzlarına kodlayın.",
      btn_download_fasta: "FASTA İndir",
      btn_encode: "DNA Havuzunu Sentezle",
      payload_label: "Dijital Veri Yükü (Metin / JSON / UTF-8)",
      presets_label: "Biyoloji Örnekleri:",
      redundancy_label: "XOR Parite Yedekliliği",
      chunk_label: "Damlacık Yük Boyutu",
      base_legend: "Nükleotid Kodu:",
      kpi_oligos: "Sentezlenen Oligo",
      kpi_density: "Kodlama Yoğunluğu",
      kpi_gc: "Ortalama GC Oranı",
      kpi_hp: "Maks. Homopolimer",
      kpi_hp_sub: "Gövdede sıfır tekrar",
      kpi_score: "Sentez Hazırlık Skoru",
      pool_viz_title: "Sentezlenmiş DNA Oligo Havuzu Görselleştiricisi",
      pool_viz_hint: "Herhangi bir zincirin üzerine gelerek veya tıklayarak 5'→3' baz dizisini, restriksiyon enzimi taramasını ve firkete (hairpin) yapısını inceleyin.",
      qc_sandbox_title: "Özel Oligo Islak-Lab Kalite Kontrol Tezgahı (Homopolimer, EcoRI ve Hairpin Testi)",
      btn_qc_bad: "Kusurlu Örnek Yükle",
      btn_qc_run: "Kalite Kontrol Yap",
      sim_title: "Islak-Lab Zaman Makinesi ve Sekanslama Simülatörü",
      sim_desc: "Sentezlenen DNA havuzunu yüzyıllık Arrhenius depürinasyon bozunmasına, PCR amplifikasyon sapmasına ve Illumina veya Nanopore sekanslama hatalarına maruz bırakıp kurtarmayı test edin.",
      btn_simulate: "Islak-Lab Simülasyonunu Başlat",
      scenarios_label: "Arşiv Senaryoları:",
      sc_fresh: "Taze Lab (0 yıl)",
      sc_century: "Yüzyıllık Kasa (150 yıl @ 20°C)",
      sc_millennium: "Binyıl Soğuk Arşiv (1000 yıl @ 4°C, Nanopore)",
      sc_heat: "Tropikal Stres (55 yıl @ 37°C)",
      sc_cryo: "Kriyo Dondurucu (1000 yıl @ -20°C)",
      years_label: "Saklama Süresi",
      temp_label: "Saklama Sıcaklığı",
      platform_label: "Sekanslama Platformu",
      plat_note_illumina: "Yüksek doğruluklu, baz değişimi baskın kısa okumalar",
      plat_note_nanopore: "Baz değişimi + indel hataları bantlı MSA ile onarılır",
      cov_label: "Sekanslama Kapsama Derinliği",
      seed_label: "Tohum",
      btn_rand_seed: "Rastgele",
      sim_viz_title: "Canlı Yaşlanma, Sekanslama ve XOR Parite Kurtarma Akışı",
      sim_viz_hint: "Canlı havuz durumu: yaşlanmada düşen zincirler kırmızı; parlayan turkuaz yaylar eksik veri zincirlerini matematiksel olarak kurtaran XOR parite oligolarını gösterir.",
      leg_intact: "Sağlam / Onarıldı",
      leg_parity_rec: "Pariteyle Kurtarıldı",
      leg_parity: "Parite Zinciri",
      leg_dropped: "Düştü / Kayıp",
      sim_kpi_hl: "Arrhenius Yarı Ömür (t½)",
      sim_kpi_surv: "Hayatta Kalan Oligo",
      sim_kpi_reads: "Sekanslanan Okuma",
      sim_kpi_corr: "Bozulan Bazlar",
      sim_kpi_corr_sub: "Deaminasyon + Sekans hatası",
      sim_kpi_rep: "Konsensüsle Onarılan",
      sim_kpi_par: "Pariteyle Kurtarılan",
      crc_exp: "Beklenen CRC-32",
      crc_act: "Kurtarılan CRC-32",
      recovered_label: "Kurtarılan Dijital Veri:",
      footer_note: "Bağımlılıksız Python 3.10+ Biyoinformatik Laboratuvarı · MIT Lisansı © 2026 Muhammed Emir Esti",
      verdict_pass_title: "BİT-BİREBİR KURTARMA DOĞRULANDI — CRC-32 EŞLEŞTİ",
      verdict_pass_sub: "Konsensüs oylaması ve GF(2) XOR silinme kod çözümü orijinal veriyi %100 eksiksiz kurtardı.",
      verdict_fail_title: "KURTARMA BAŞARISIZ — SİLİNME EŞİĞİ AŞILDI",
      verdict_fail_sub: "DNA depürinasyonu mevcut yedeklilik sınırından fazla zinciri yok etti. XOR pariteyi artırın veya sıcaklığı düşürün.",
      yr_unit: "yıl",
      data_tag: "VERİ",
      parity_tag: "PARİTE",
      pass_tag: "GEÇTİ",
      warn_tag: "UYARI",
      enzymes_none: "0 restriksiyon bölgesi",
      hairpins_none: "0 firkete",
      status_intact: "SAĞLAM",
      status_repaired: "KONSENSÜS ONARDI",
      status_parity_recovered: "PARİTE KURTARDI",
      status_lost: "KAYIP / SİLİNDİ",
      status_parity_used: "XOR AKTİF",
      status_parity_standby: "XOR HAZIR",
      status_dropped: "DÜŞTÜ",
      status_corrupted: "BOZULDU",
    },
  };

  const BASE_COLORS = {
    A: "#34d399",
    T: "#f43f5e",
    G: "#fbbf24",
    C: "#38bdf8",
  };

  const state = {
    lang: localStorage.getItem("helixfs_lang") || "en",
    presets: [],
    chunkSize: 16,
    platform: "illumina",
    temperature: 20,
    pool: null,
    fasta: "",
    selectedOligoIdx: 0,
    simulation: null,
    animPhase: 0,
    animRaf: null,
    poolRowHeight: 28,
    poolPaddingTop: 22,
  };

  const $ = (id) => document.getElementById(id);

  function t(key) {
    return (I18N[state.lang] && I18N[state.lang][key]) || I18N.en[key] || key;
  }

  function applyTranslations() {
    document.documentElement.lang = state.lang;
    document.querySelectorAll("[data-i18n]").forEach((el) => {
      const key = el.getAttribute("data-i18n");
      if (key) el.textContent = t(key);
    });
    document.querySelectorAll(".lang-btn").forEach((btn) => {
      btn.classList.toggle("active", btn.dataset.lang === state.lang);
    });
    renderPresets();
    updatePlatformNote();
    updateSliderLabels();
    if (state.pool) {
      renderPoolKPIs();
      renderOligoInspector(state.selectedOligoIdx);
      drawPoolCanvas();
    }
    if (state.simulation) {
      renderSimKPIs();
      renderVerdict();
    }
  }

  function formatHalfLife(years) {
    if (!Number.isFinite(years) || years > 1e9) return `> 10⁹ ${t("yr_unit")}`;
    if (years >= 1e6) return `${(years / 1e6).toFixed(1)}M ${t("yr_unit")}`;
    if (years >= 1e4) return `${(years / 1e3).toFixed(1)}k ${t("yr_unit")}`;
    return `${years.toFixed(1)} ${t("yr_unit")}`;
  }

  function updateByteCounter() {
    const bytes = new TextEncoder().encode($("payload-input").value).length;
    $("byte-counter").textContent = `${bytes} B`;
  }

  function updateSliderLabels() {
    $("redundancy-value").textContent = `${$("redundancy-slider").value}%`;
    $("chunk-value").textContent = `${state.chunkSize} B`;
    $("years-value").textContent = `${$("years-slider").value} ${t("yr_unit")}`;
    $("temp-value").textContent = `${state.temperature}°C`;
    $("cov-value").textContent = `${$("cov-slider").value}×`;
  }

  function updatePlatformNote() {
    if (state.platform === "illumina") {
      $("platform-rate-badge").textContent = "Sub 0.8% · Indel 0.04%";
      $("platform-note").textContent = t("plat_note_illumina");
    } else {
      $("platform-rate-badge").textContent = "Sub 1.4% · Indel 1.6%";
      $("platform-note").textContent = t("plat_note_nanopore");
    }
  }

  async function apiCall(url, method = "GET", body = null) {
    const opts = { method, headers: {} };
    if (body !== null) {
      opts.headers["Content-Type"] = "application/json";
      opts.body = JSON.stringify(body);
    }
    const res = await fetch(url, opts);
    const data = await res.json();
    if (!res.ok) {
      throw new Error(data.error || `HTTP ${res.status}`);
    }
    return data;
  }

  function renderPresets() {
    const box = $("preset-chips");
    box.innerHTML = "";
    state.presets.forEach((p, idx) => {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "chip";
      if ($("payload-input").value === p.text) btn.classList.add("active");
      btn.textContent = state.lang === "tr" ? p.name_tr : p.name_en;
      btn.addEventListener("click", () => {
        $("payload-input").value = p.text;
        updateByteCounter();
        box.querySelectorAll(".chip").forEach((c) => c.classList.remove("active"));
        btn.classList.add("active");
        runEncodeAndSimulate();
      });
      box.appendChild(btn);
      if (idx === 0 && !$("payload-input").value) {
        $("payload-input").value = p.text;
        btn.classList.add("active");
      }
    });
    updateByteCounter();
  }

  function renderPoolKPIs() {
    const p = state.pool;
    if (!p) return;
    const qc = p.pool_qc;
    $("kpi-oligos").textContent = `${p.total_oligos}`;
    $("kpi-oligos-sub").textContent = `${p.num_data_oligos} ${t("data_tag")} + ${p.num_parity_oligos} ${t("parity_tag")}`;
    $("kpi-density").textContent = `${p.body_density_bits_per_nt.toFixed(2)} b/nt`;
    $("kpi-density-sub").textContent = `Net ${p.net_density_bits_per_nt.toFixed(2)} b/nt · ${p.total_nucleotides} nt`;
    $("kpi-gc").textContent = `${qc.mean_gc.toFixed(1)}%`;
    $("kpi-gc-sub").textContent = `${qc.min_gc.toFixed(1)}–${qc.max_gc.toFixed(1)}%`;
    $("kpi-hp").textContent = `${qc.max_homopolymer} nt`;
    $("kpi-score").textContent = `${qc.mean_readiness_score.toFixed(1)}/100`;
    $("kpi-score-sub").textContent = `${qc.passed_oligos}/${qc.total_oligos} ${t("pass_tag")} · ${qc.total_restriction_sites} Enz · ${qc.total_hairpins} HP`;
    $("oligo-len-badge").textContent = `${p.oligo_length} nt`;
    $("primer5-badge").textContent = `5' ${p.primer_5}`;
    $("primer3-badge").textContent = `3' ${p.primer_3}`;
    $("btn-download-fasta").disabled = !state.fasta;
  }

  function renderOligoInspector(idx) {
    const p = state.pool;
    if (!p || !p.oligos.length) return;
    const clamped = Math.max(0, Math.min(idx, p.oligos.length - 1));
    state.selectedOligoIdx = clamped;
    const o = p.oligos[clamped];
    const qc = o.qc;

    $("insp-title").textContent = `Oligo #${o.oligo_id}`;
    const roleTag = $("insp-role");
    roleTag.textContent = o.role === "data" ? t("data_tag") : t("parity_tag");
    roleTag.className = `insp-tag ${o.role === "parity" ? "parity" : ""}`;

    const srcStr = o.role === "parity" ? `XOR(${o.source_indices.join("⊕")})` : `Chunk #${o.source_indices[0]}`;
    const enzStr = qc.restriction_sites.length ? `${qc.restriction_sites.length} sites` : t("enzymes_none");
    const hpStr = qc.hairpins.length ? `${qc.hairpins.length} hairpins` : t("hairpins_none");
    $("insp-metrics").textContent =
      `${srcStr} · ${o.length} nt · GC ${qc.gc_content.toFixed(1)}% · MaxHP ${qc.max_homopolymer} · ${enzStr} · ${hpStr} · Score ${qc.readiness_score.toFixed(1)}/100`;

    const seq = o.sequence;
    const p5Len = p.primer_5.length;
    const p3Start = seq.length - p.primer_3.length;
    let html = "";
    for (let i = 0; i < seq.length; i++) {
      const ch = seq[i];
      const isPrimer = i < p5Len || i >= p3Start;
      html += `<span class="b-${ch}${isPrimer ? " b-primer" : ""}">${ch}</span>`;
    }
    $("insp-seq").innerHTML = html;
  }

  function drawPoolCanvas() {
    const canvas = $("pool-canvas");
    const p = state.pool;
    if (!p || !p.oligos.length) return;

    const dpr = window.devicePixelRatio || 1;
    const cssWidth = Math.max(820, canvas.parentElement.clientWidth - 2);
    const rowH = state.poolRowHeight;
    const padTop = state.poolPaddingTop;
    const cssHeight = Math.max(190, padTop + p.oligos.length * rowH + 18);

    canvas.width = Math.floor(cssWidth * dpr);
    canvas.height = Math.floor(cssHeight * dpr);
    canvas.style.width = `${cssWidth}px`;
    canvas.style.height = `${cssHeight}px`;

    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, cssWidth, cssHeight);

    const leftLabelW = 104;
    const rightMetaW = 205;
    const strandX = leftLabelW;
    const strandW = Math.max(240, cssWidth - leftLabelW - rightMetaW);
    const p5Len = p.primer_5.length;
    const p3Len = p.primer_3.length;

    // Header labels
    ctx.font = "600 10.5px ui-monospace, Consolas, monospace";
    ctx.fillStyle = "#64748b";
    ctx.fillText("STRAND ID", 14, 14);
    ctx.fillText("5' PRIMER  |  ROTATING-TRIT BODY (ZERO HOMOPOLYMERS)  |  3' PRIMER", strandX, 14);
    ctx.fillText("GC%      HP   SCORE", strandX + strandW + 14, 14);

    p.oligos.forEach((o, idx) => {
      const y = padTop + idx * rowH;
      const isSelected = idx === state.selectedOligoIdx;

      if (isSelected) {
        ctx.fillStyle = "rgba(56, 189, 248, 0.11)";
        ctx.fillRect(4, y - 2, cssWidth - 8, rowH - 2);
        ctx.strokeStyle = "rgba(56, 189, 248, 0.45)";
        ctx.lineWidth = 1;
        ctx.strokeRect(4.5, y - 1.5, cssWidth - 9, rowH - 3);
      }

      // Role pill & ID
      const isParity = o.role === "parity";
      ctx.fillStyle = isParity ? "rgba(167, 139, 250, 0.2)" : "rgba(56, 189, 248, 0.16)";
      ctx.fillRect(12, y + 3, 82, 18);
      ctx.fillStyle = isParity ? "#c4b5fd" : "#7dd3fc";
      ctx.font = "700 10.5px ui-monospace, Consolas, monospace";
      ctx.fillText(`${isParity ? "PAR" : "DAT"} #${String(o.oligo_id).padStart(2, "0")}`, 18, y + 15.5);

      // Draw nucleotide tiles
      const seq = o.sequence;
      const ntW = strandW / seq.length;
      const barY = y + 4;
      const barH = 16;

      for (let b = 0; b < seq.length; b++) {
        const ch = seq[b];
        const isPrimer = b < p5Len || b >= seq.length - p3Len;
        ctx.fillStyle = BASE_COLORS[ch] || "#94a3b8";
        ctx.globalAlpha = isPrimer ? 0.45 : 0.94;
        const bx = strandX + b * ntW;
        ctx.fillRect(bx, barY, Math.max(1.2, ntW - 0.55), barH);
      }
      ctx.globalAlpha = 1;

      // Subtle divider lines marking primer boundaries
      ctx.strokeStyle = "rgba(248, 250, 252, 0.42)";
      ctx.lineWidth = 1;
      const p5X = strandX + p5Len * ntW;
      const p3X = strandX + (seq.length - p3Len) * ntW;
      ctx.beginPath();
      ctx.moveTo(p5X, barY - 1);
      ctx.lineTo(p5X, barY + barH + 1);
      ctx.moveTo(p3X, barY - 1);
      ctx.lineTo(p3X, barY + barH + 1);
      ctx.stroke();

      // GC mini bar + metrics
      const metaX = strandX + strandW + 14;
      const gc = o.qc.gc_content;
      ctx.fillStyle = "#1e293b";
      ctx.fillRect(metaX, y + 7, 46, 8);
      ctx.fillStyle = gc >= 40 && gc <= 60 ? "#38bdf8" : "#f43f5e";
      ctx.fillRect(metaX, y + 7, Math.min(46, (gc / 100) * 46), 8);

      ctx.font = "600 10.5px ui-monospace, Consolas, monospace";
      ctx.fillStyle = "#cbd5e1";
      ctx.fillText(`${gc.toFixed(0)}%`, metaX + 51, y + 15);

      ctx.fillStyle = o.qc.max_homopolymer <= 1 ? "#34d399" : "#fbbf24";
      ctx.fillText(`HP:${o.qc.max_homopolymer}`, metaX + 86, y + 15);

      ctx.fillStyle = o.qc.readiness_score >= 95 ? "#2dd4bf" : o.qc.readiness_score >= 75 ? "#fbbf24" : "#f43f5e";
      ctx.fillText(`${o.qc.readiness_score.toFixed(0)}/100`, metaX + 130, y + 15);
    });
  }

  function renderSimKPIs() {
    const s = state.simulation;
    if (!s) return;
    $("sim-kpi-hl").textContent = formatHalfLife(s.half_life_years);
    $("sim-kpi-surv-p").textContent = `P(surv) = ${(s.survival_probability * 100).toFixed(1)}%`;

    $("sim-kpi-surv").textContent = `${s.surviving_oligos_pct.toFixed(1)}%`;
    $("sim-kpi-surv-sub").textContent = `${s.surviving_oligos}/${s.total_oligos} (${s.dropped_oligos} dropped)`;

    $("sim-kpi-reads").textContent = `${s.total_reads}`;
    $("sim-kpi-bases").textContent = `${s.total_bases_sequenced.toLocaleString()} nt`;

    $("sim-kpi-corr").textContent = `${s.corrupted_bases}`;
    $("sim-kpi-rep").textContent = `${s.consensus_repaired_bases}`;
    const repPct = s.corrupted_bases > 0 ? ((s.consensus_repaired_bases / s.corrupted_bases) * 100).toFixed(1) : "100.0";
    $("sim-kpi-rep-sub").textContent = `${repPct}% neutralised · ${s.consensus_valid_oligos} oligos`;

    $("sim-kpi-par").textContent = `${s.parity_recovered_oligos}`;
    $("sim-kpi-par-sub").textContent =
      s.unrecoverable_data_oligos > 0
        ? `${s.unrecoverable_data_oligos} unrecoverable`
        : "GF(2) XOR Erasure";
  }

  function renderVerdict() {
    const s = state.simulation;
    if (!s) return;
    const card = $("verdict-card");
    const ok = Boolean(s.crc32_verified && s.bit_exact_match);
    card.classList.remove("verdict-pass", "verdict-fail");
    card.classList.add(ok ? "verdict-pass" : "verdict-fail");

    $("verdict-icon").textContent = ok ? "✓" : "✕";
    $("verdict-title").textContent = ok ? t("verdict_pass_title") : t("verdict_fail_title");
    $("verdict-sub").textContent = ok ? t("verdict_pass_sub") : (s.error || t("verdict_fail_sub"));
    $("crc-expected").textContent = s.crc32_expected || "—";
    $("crc-actual").textContent = s.crc32_actual || "FAILED";
    $("recovered-output").textContent = ok
      ? s.recovered_text
      : `[${s.error || "Insufficient surviving oligos for GF(2) erasure reconstruction"}]`;
  }

  function drawSimCanvasFrame() {
    const canvas = $("sim-canvas");
    const s = state.simulation;
    if (!s || !s.per_oligo_status || !s.per_oligo_status.length) return;

    const statuses = s.per_oligo_status;
    const dpr = window.devicePixelRatio || 1;
    const cssWidth = Math.max(820, canvas.parentElement.clientWidth - 2);
    const rowH = 26;
    const padTop = 26;
    const cssHeight = Math.max(200, padTop + statuses.length * rowH + 18);

    if (canvas.width !== Math.floor(cssWidth * dpr) || canvas.height !== Math.floor(cssHeight * dpr)) {
      canvas.width = Math.floor(cssWidth * dpr);
      canvas.height = Math.floor(cssHeight * dpr);
      canvas.style.width = `${cssWidth}px`;
      canvas.style.height = `${cssHeight}px`;
    }

    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, cssWidth, cssHeight);

    const phase = state.animPhase;
    const leftX = 104;
    const barW = Math.max(260, cssWidth - 365);
    const statusX = leftX + barW + 22;

    // Header row
    ctx.font = "600 10.5px ui-monospace, Consolas, monospace";
    ctx.fillStyle = "#64748b";
    ctx.fillText("OLIGO", 14, 15);
    ctx.fillText(
      `WET-LAB TUBE (${s.years} yr @ ${s.temperature_c}°C · ${s.platform.toUpperCase()} ${s.coverage}×)`,
      leftX,
      15
    );
    ctx.fillText("READS   ERR/FIX   FATE", statusX, 15);

    const parityActiveRows = [];
    const recoveredRows = [];

    statuses.forEach((st, idx) => {
      const y = padTop + idx * rowH;
      const midY = y + 11;

      if (st.status === "parity_used") parityActiveRows.push(midY);
      if (st.status === "parity_recovered") recoveredRows.push(midY);

      // Left oligo label
      const isParity = st.role === "parity";
      ctx.fillStyle = isParity ? "rgba(167, 139, 250, 0.18)" : "rgba(56, 189, 248, 0.14)";
      ctx.fillRect(12, y + 2, 82, 18);
      ctx.fillStyle = isParity ? "#c4b5fd" : "#7dd3fc";
      ctx.font = "700 10.5px ui-monospace, Consolas, monospace";
      ctx.fillText(`${isParity ? "PAR" : "DAT"} #${String(st.oligo_id).padStart(2, "0")}`, 18, y + 14.5);

      // Strand fate bar
      const barY = y + 4;
      const barH = 14;
      let fill = "#34d399";
      let alpha = 0.85;
      let statusLabel = t(`status_${st.status}`) || st.status.toUpperCase();
      let labelColor = "#34d399";

      if (st.status === "intact") {
        fill = "#34d399";
        labelColor = "#34d399";
      } else if (st.status === "repaired") {
        fill = "#38bdf8";
        labelColor = "#38bdf8";
      } else if (st.status === "parity_recovered") {
        fill = "#2dd4bf";
        labelColor = "#2dd4bf";
      } else if (st.status === "parity_used" || st.status === "parity_standby") {
        fill = "#a78bfa";
        labelColor = "#c4b5fd";
      } else {
        fill = "#f43f5e";
        alpha = 0.28;
        labelColor = "#fb7185";
      }

      // Background track
      ctx.fillStyle = "rgba(30, 41, 59, 0.55)";
      ctx.fillRect(leftX, barY, barW, barH);

      if (st.status === "dropped" || st.status === "lost" || st.status === "corrupted") {
        // Fractured red DNA segments
        ctx.fillStyle = "#f43f5e";
        ctx.globalAlpha = 0.35 + 0.15 * Math.sin(phase * 3 + idx);
        const segs = 12;
        const segW = barW / segs;
        for (let k = 0; k < segs; k++) {
          if ((k + idx) % 3 !== 0) {
            ctx.fillRect(leftX + k * segW + 2, barY + 3, segW - 6, barH - 6);
          }
        }
        ctx.globalAlpha = 1;
      } else if (st.status === "parity_recovered") {
        // Glowing teal XOR-reconstructed strand with traveling energy sweep
        const grad = ctx.createLinearGradient(leftX, 0, leftX + barW, 0);
        grad.addColorStop(0, "rgba(45, 212, 191, 0.45)");
        const sweep = (phase * 0.45 + idx * 0.13) % 1;
        grad.addColorStop(Math.max(0.02, Math.min(0.98, sweep)), "rgba(45, 212, 191, 0.98)");
        grad.addColorStop(1, "rgba(56, 189, 248, 0.5)");
        ctx.fillStyle = grad;
        ctx.fillRect(leftX, barY, barW, barH);
        ctx.strokeStyle = "#2dd4bf";
        ctx.lineWidth = 1.2;
        ctx.strokeRect(leftX + 0.5, barY + 0.5, barW - 1, barH - 1);
      } else {
        // Surviving strand + animated sequencing mutation/repair ticks
        ctx.fillStyle = fill;
        ctx.globalAlpha = alpha;
        ctx.fillRect(leftX, barY, barW, barH);
        ctx.globalAlpha = 1;

        if (st.mutated_bases > 0) {
          const tickCount = Math.min(24, st.mutated_bases);
          for (let m = 0; m < tickCount; m++) {
            const frac = ((m * 37 + idx * 19) % 97) / 97;
            const tx = leftX + frac * (barW - 4);
            const pulse = 0.5 + 0.5 * Math.sin(phase * 4 + m + idx);
            ctx.fillStyle = st.repaired_bases > 0
              ? `rgba(251, 191, 36, ${0.4 + 0.55 * pulse})`
              : `rgba(244, 63, 94, ${0.65 + 0.35 * pulse})`;
            ctx.fillRect(tx, barY, 2.5, barH);
          }
        }
      }

      // Telemetry text columns
      ctx.font = "600 10.5px ui-monospace, Consolas, monospace";
      ctx.fillStyle = "#cbd5e1";
      ctx.fillText(`${String(st.read_count).padStart(2, " ")}×`, statusX, y + 14.5);
      ctx.fillStyle = st.mutated_bases > 0 ? "#fbbf24" : "#64748b";
      ctx.fillText(`${st.mutated_bases}/${st.repaired_bases}`, statusX + 46, y + 14.5);
      ctx.fillStyle = labelColor;
      ctx.fillText(statusLabel, statusX + 102, y + 14.5);
    });

    // Draw animated glowing teal XOR parity recovery arcs from active parity strands to recovered data strands!
    if (parityActiveRows.length && recoveredRows.length) {
      const arcAnchorX = leftX + barW + 4;
      recoveredRows.forEach((targetY, rIdx) => {
        const srcY = parityActiveRows[rIdx % parityActiveRows.length];
        const ctrlX = arcAnchorX + 16 + (rIdx % 3) * 5;
        ctx.save();
        ctx.beginPath();
        ctx.moveTo(arcAnchorX, srcY);
        ctx.quadraticCurveTo(ctrlX, (srcY + targetY) / 2, arcAnchorX, targetY);
        ctx.strokeStyle = `rgba(45, 212, 191, ${0.5 + 0.45 * Math.sin(phase * 4 + rIdx)})`;
        ctx.lineWidth = 1.8;
        ctx.stroke();

        // Animated pulse particle traveling along the quadratic Bezier curve
        const u = (phase * 0.75 + rIdx * 0.27) % 1;
        const inv = 1 - u;
        const px = inv * inv * arcAnchorX + 2 * inv * u * ctrlX + u * u * arcAnchorX;
        const py = inv * inv * srcY + 2 * inv * u * ((srcY + targetY) / 2) + u * u * targetY;
        ctx.fillStyle = "#5eead4";
        ctx.beginPath();
        ctx.arc(px, py, 2.8, 0, Math.PI * 2);
        ctx.fill();
        ctx.restore();
      });
    }
  }

  function startSimAnimation() {
    if (state.animRaf) cancelAnimationFrame(state.animRaf);
    const tick = () => {
      state.animPhase += 0.025;
      drawSimCanvasFrame();
      state.animRaf = requestAnimationFrame(tick);
    };
    state.animRaf = requestAnimationFrame(tick);
  }

  async function runEncodeOnly() {
    const text = $("payload-input").value;
    const redundancy = Number($("redundancy-slider").value) / 100;
    const data = await apiCall("/api/encode", "POST", {
      text,
      redundancy,
      chunk_size: state.chunkSize,
      compress: true,
    });
    state.pool = data.pool;
    state.fasta = data.fasta;
    state.selectedOligoIdx = 0;
    renderPoolKPIs();
    renderOligoInspector(0);
    drawPoolCanvas();
  }

  async function runEncodeAndSimulate() {
    const text = $("payload-input").value;
    const redundancy = Number($("redundancy-slider").value) / 100;
    const years = Number($("years-slider").value);
    const coverage = Number($("cov-slider").value);
    const seed = Number($("seed-input").value) || 42;

    try {
      const data = await apiCall("/api/simulate", "POST", {
        text,
        redundancy,
        chunk_size: state.chunkSize,
        compress: true,
        years,
        temperature_c: state.temperature,
        platform: state.platform,
        coverage,
        seed,
      });
      state.pool = data.pool;
      state.fasta = data.fasta;
      state.simulation = data.simulation;
      if (state.selectedOligoIdx >= state.pool.oligos.length) {
        state.selectedOligoIdx = 0;
      }
      renderPoolKPIs();
      renderOligoInspector(state.selectedOligoIdx);
      drawPoolCanvas();
      renderSimKPIs();
      renderVerdict();
      startSimAnimation();
    } catch (err) {
      $("verdict-card").className = "verdict-card verdict-fail";
      $("verdict-icon").textContent = "!";
      $("verdict-title").textContent = "Error";
      $("verdict-sub").textContent = err.message;
    }
  }

  async function runCustomQC() {
    const seq = $("qc-seq-input").value.trim();
    const box = $("qc-result-box");
    if (!seq) return;
    try {
      const data = await apiCall("/api/qc", "POST", { sequence: seq });
      const qc = data.qc;
      const sites = qc.restriction_sites.map((r) => `${r.enzyme}(${r.motif}@${r.start})`).join(", ") || "none";
      const hps = qc.hairpins.map((h) => `${h.stem_length}bp stem / ${h.loop_length}nt loop @${h.stem5_start}`).join("; ") || "none";
      const issues = qc.issues.length ? `\nIssues: ${qc.issues.join(" | ")}` : "\nIssues: None (Wet-lab synthesis ready!)";
      box.classList.add("visible");
      box.textContent =
        `Status: ${qc.passed ? "PASS" : "FAIL"}  |  Synthesis Readiness Score: ${qc.readiness_score}/100\n` +
        `Length: ${qc.sequence_length} nt  |  GC: ${qc.gc_content}%  |  Max Homopolymer: ${qc.max_homopolymer} nt\n` +
        `Restriction Sites: ${sites}\n` +
        `Hairpins (>=6 bp stem): ${hps}` +
        issues;
    } catch (err) {
      box.classList.add("visible");
      box.textContent = `QC Error: ${err.message}`;
    }
  }

  function downloadFasta() {
    if (!state.fasta) return;
    const blob = new Blob([state.fasta], { type: "text/plain;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = "helixfs_oligo_pool.fasta";
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }

  function bindEvents() {
    // Language toggle
    document.querySelectorAll(".lang-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.lang = btn.dataset.lang;
        localStorage.setItem("helixfs_lang", state.lang);
        applyTranslations();
      });
    });

    $("payload-input").addEventListener("input", updateByteCounter);
    $("btn-encode").addEventListener("click", runEncodeAndSimulate);
    $("btn-download-fasta").addEventListener("click", downloadFasta);
    $("btn-simulate").addEventListener("click", runEncodeAndSimulate);

    // Redundancy slider
    $("redundancy-slider").addEventListener("input", updateSliderLabels);
    $("redundancy-slider").addEventListener("change", runEncodeAndSimulate);

    // Chunk size selector
    $("chunk-selector").querySelectorAll(".seg-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.chunkSize = Number(btn.dataset.chunk);
        $("chunk-selector").querySelectorAll(".seg-btn").forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
        updateSliderLabels();
        runEncodeAndSimulate();
      });
    });

    // Pool canvas hover/click oligo inspector
    const inspectAt = (ev) => {
      if (!state.pool) return;
      const rect = $("pool-canvas").getBoundingClientRect();
      const y = ev.clientY - rect.top;
      const idx = Math.floor((y - state.poolPaddingTop) / state.poolRowHeight);
      if (idx >= 0 && idx < state.pool.oligos.length && idx !== state.selectedOligoIdx) {
        renderOligoInspector(idx);
        drawPoolCanvas();
      }
    };
    $("pool-canvas").addEventListener("click", inspectAt);
    $("pool-canvas").addEventListener("mousemove", inspectAt);

    // Simulator sliders & quick buttons
    $("years-slider").addEventListener("input", updateSliderLabels);
    $("years-slider").addEventListener("change", runEncodeAndSimulate);

    $("temp-slider").addEventListener("input", () => {
      state.temperature = Number($("temp-slider").value);
      document.querySelectorAll(".temp-quick-row .mini-btn").forEach((b) => {
        b.classList.toggle("active", Number(b.dataset.temp) === state.temperature);
      });
      updateSliderLabels();
    });
    $("temp-slider").addEventListener("change", runEncodeAndSimulate);

    document.querySelectorAll(".temp-quick-row .mini-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.temperature = Number(btn.dataset.temp);
        $("temp-slider").value = Math.max(-20, Math.min(37, state.temperature));
        document.querySelectorAll(".temp-quick-row .mini-btn").forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
        updateSliderLabels();
        runEncodeAndSimulate();
      });
    });

    $("platform-selector").querySelectorAll(".seg-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.platform = btn.dataset.platform;
        $("platform-selector").querySelectorAll(".seg-btn").forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
        updatePlatformNote();
        runEncodeAndSimulate();
      });
    });

    $("cov-slider").addEventListener("input", updateSliderLabels);
    $("cov-slider").addEventListener("change", runEncodeAndSimulate);
    $("seed-input").addEventListener("change", runEncodeAndSimulate);

    $("btn-rand-seed").addEventListener("click", () => {
      $("seed-input").value = Math.floor(Math.random() * 99999) + 1;
      runEncodeAndSimulate();
    });

    // Scenario chips
    $("scenario-chips").querySelectorAll(".chip").forEach((chip) => {
      chip.addEventListener("click", () => {
        $("scenario-chips").querySelectorAll(".chip").forEach((c) => c.classList.remove("active"));
        chip.classList.add("active");
        $("years-slider").value = chip.dataset.years;
        state.temperature = Number(chip.dataset.temp);
        $("temp-slider").value = Math.max(-20, Math.min(37, state.temperature));
        document.querySelectorAll(".temp-quick-row .mini-btn").forEach((b) => {
          b.classList.toggle("active", Number(b.dataset.temp) === state.temperature);
        });
        state.platform = chip.dataset.plat;
        $("platform-selector").querySelectorAll(".seg-btn").forEach((b) => {
          b.classList.toggle("active", b.dataset.platform === state.platform);
        });
        $("cov-slider").value = chip.dataset.cov;
        updatePlatformNote();
        updateSliderLabels();
        runEncodeAndSimulate();
      });
    });

    // Custom QC bench
    $("btn-qc-bad").addEventListener("click", () => {
      $("qc-seq-input").value = "ACGTAAAAAGAATTCGGATCCACGTCGATTTTTATCGACGTGCGGCCGC";
      runCustomQC();
    });
    $("btn-qc-run").addEventListener("click", runCustomQC);

    window.addEventListener("resize", () => {
      if (state.pool) drawPoolCanvas();
      if (state.simulation) drawSimCanvasFrame();
    });
  }

  async function init() {
    bindEvents();
    try {
      const presetData = await apiCall("/api/presets");
      state.presets = presetData.presets || [];
    } catch {
      state.presets = [
        {
          id: "default",
          name_en: "Rosalind Franklin",
          name_tr: "Rosalind Franklin",
          text: "Science and everyday life cannot and should not be separated. -- Rosalind Franklin (1952)",
        },
      ];
    }
    applyTranslations();
    await runEncodeAndSimulate();
  }

  document.addEventListener("DOMContentLoaded", init);
})();
