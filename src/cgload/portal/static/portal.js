/* cgload portal: starts the genome browser where a page has one, lets a
   visitor add tracks from files on their own computer, copies a shown
   sequence, gives the filter of features its sliders, and on the BLAST page
   lets the blastn task be chosen only when the program is blastn.
   Loaded as a file of the portal itself: the pages carry no inline script. */
(function () {
  "use strict";
  /* An index names the file it indexes: x.bam.bai or x.bai, x.vcf.gz.tbi. */
  var INDEX = /\.(bai|crai|csi|tbi|idx)$/i;
  function indexOf(file, indexes) {
    var bare = file.name.replace(/\.[^.]+$/, "");
    return indexes.filter(function (index) {
      var stem = index.name.replace(INDEX, "");
      return stem === file.name || stem === bare;
    })[0];
  }
  /* A visitor's own files, as tracks: igv.js reads them in the visitor's
     browser, and nothing is sent to the portal (D-123). */
  function ownTracks(browser) {
    var block = document.getElementById("igv-own");
    var input = document.getElementById("igv-files");
    var said = document.getElementById("igv-files-said");
    if (!block || !input || !said) {
      return;
    }
    function note(text) {
      said.textContent = said.textContent ? said.textContent + " " + text : text;
    }
    input.addEventListener("change", function () {
      var files = Array.prototype.slice.call(input.files);
      var indexes = files.filter(function (file) { return INDEX.test(file.name); });
      var tracks = files.filter(function (file) { return !INDEX.test(file.name); });
      said.textContent = "";
      if (!tracks.length && indexes.length) {
        note("An index is not a track: choose it with the file it indexes.");
      }
      tracks.forEach(function (file) {
        var config = { url: file, name: file.name };
        var index = indexOf(file, indexes);
        if (index) {
          config.indexURL = index;
        }
        browser.loadTrack(config).then(function () {
          note(file.name + " added.");
        }, function (error) {
          note(file.name + " could not be added: " +
               (error && error.message ? error.message : String(error)));
        });
      });
      input.value = "";
    });
    block.hidden = false;
  }
  function start() {
    var element = document.getElementById("igv");
    if (!element || typeof igv === "undefined") {
      return;
    }
    var data = element.dataset;
    var options = {
      reference: { id: data.name, name: data.name, fastaURL: data.fasta, indexURL: data.fai },
      locus: data.locus,
      loadDefaultGenomes: false,
      showSampleNames: false,
      search: { url: data.locate, type: "json", coords: 1, timeout: 5000 },
      tracks: []
    };
    if (data.aliases) {
      /* Other names of the genome's sequences (D-125): a track whose file says
         chrI is drawn on NC_001133.9, and the browser's box takes either. */
      options.reference.aliasURL = data.aliases;
    }
    if (data.gff && data.tbi) {
      options.tracks.push({
        name: "Annotation, as stored by cgload",
        type: "annotation",
        format: "gff3",
        url: data.gff,
        indexURL: data.tbi,
        displayMode: "EXPANDED",
        height: 320,
        visibilityWindow: 2000000
      });
    }
    igv.createBrowser(element, options).then(ownTracks, function (error) {
      element.textContent = "The genome browser could not start: " + error;
    });
  }
  function blastForm() {
    var form = document.querySelector("form.blast");
    if (!form) {
      return;
    }
    var program = form.querySelector("select[name=program]");
    var task = form.querySelector("select[name=task]");
    if (!program || !task) {
      return;
    }
    // A disabled menu is not sent; the server uses blastn's default task then.
    function follow() {
      task.disabled = program.value !== "blastn";
    }
    program.addEventListener("change", follow);
    follow();
  }
  /* The Copy button of a shown sequence (D-124). navigator.clipboard works only
     over HTTPS; over plain HTTP the page selects the sequence and asks the
     browser to copy the selection, and if it will not, leaves it selected. */
  function selectAndCopy(target) {
    var range = document.createRange();
    var selection = window.getSelection();
    var copied = false;
    range.selectNodeContents(target);
    selection.removeAllRanges();
    selection.addRange(range);
    try {
      copied = document.execCommand("copy");
    } catch (error) {
      copied = false;
    }
    if (copied) {
      selection.removeAllRanges();
    }
    return copied;
  }
  function copyButtons() {
    var buttons = document.querySelectorAll("button[data-copy]");
    Array.prototype.forEach.call(buttons, function (button) {
      var target = document.getElementById(button.getAttribute("data-copy"));
      var said = button.parentNode.querySelector(".copied");
      if (!target || !said) {
        return;
      }
      function tell(copied) {
        said.textContent = copied ? "Copied." :
          "The browser would not copy it; the sequence is selected for you to copy.";
      }
      button.addEventListener("click", function () {
        if (navigator.clipboard && window.isSecureContext) {
          navigator.clipboard.writeText(target.textContent).then(function () {
            tell(true);
          }, function () {
            tell(selectAndCopy(target));
          });
        } else {
          tell(selectAndCopy(target));
        }
      });
      button.hidden = false;
    });
  }
  /* The filter of a genome's features (D-127). Beside each pair of boxes, a
     slider with two handles; the boxes stay the form's values, so the form
     works without this script. A handle at its end leaves its box empty, which
     sets no bound. Length's slider runs from the shortest to the longest
     feature of the type chosen, on a log scale; GC content's from 0 to 100%.
     GO terms are counted per gene, so they are offered only for genes. */
  var STEPS = 200;
  function linear(low, high, step) {
    return {
      low: low, high: high,
      value: function (at) {
        return Math.round((low + at * (high - low)) / step) * step;
      },
      at: function (value) { return (value - low) / (high - low); }
    };
  }
  function logarithmic(low, high) {
    var from = Math.log(low), span = Math.log(high) - Math.log(low);
    return {
      low: low, high: high,
      value: function (at) {
        var exact = Math.exp(from + at * span);
        if (exact < 100) {
          return Math.round(exact);
        }
        var unit = Math.pow(10, Math.floor(Math.log(exact) / Math.LN10) - 1);
        return Math.round(exact / unit) * unit;
      },
      at: function (value) {
        return (Math.log(Math.min(Math.max(value, low), high)) - from) / span;
      }
    };
  }
  function slider(group, unit) {
    var boxes = group.querySelectorAll("input[type=number]");
    var least = boxes[0], most = boxes[1];
    var holder = document.createElement("span");
    var fill = document.createElement("span");
    holder.className = "dual";
    fill.className = "fill";
    holder.appendChild(fill);
    function handle() {
      var range = document.createElement("input");
      range.type = "range";
      range.min = 0;
      range.max = STEPS;
      range.step = 1;
      range.tabIndex = -1;  /* the boxes are the way in by keyboard */
      range.setAttribute("aria-hidden", "true");
      holder.appendChild(range);
      return range;
    }
    var low = handle(), high = handle();
    group.appendChild(holder);
    var scale = null;
    function paint() {
      fill.style.left = (100 * low.value / STEPS) + "%";
      fill.style.width = (100 * (high.value - low.value) / STEPS) + "%";
      /* Both handles at the top: the lower one must stay within reach. */
      low.style.zIndex = Number(low.value) >= STEPS ? 3 : "";
    }
    function fromBoxes() {
      holder.hidden = !scale;
      if (!scale) {
        return;
      }
      var a = least.value === "" ? 0 : Math.round(scale.at(Number(least.value)) * STEPS);
      var b = most.value === "" ? STEPS : Math.round(scale.at(Number(most.value)) * STEPS);
      low.value = Math.max(0, Math.min(a, STEPS));
      high.value = Math.max(Number(low.value), Math.min(b, STEPS));
      paint();
    }
    function moved(which) {
      if (Number(low.value) > Number(high.value)) {
        if (which === low) {
          low.value = high.value;
        } else {
          high.value = low.value;
        }
      }
      var a = Number(low.value), b = Number(high.value);
      least.value = a <= 0 ? "" : scale.value(a / STEPS);
      most.value = b >= STEPS ? "" : scale.value(b / STEPS);
      paint();
    }
    low.addEventListener("input", function () { moved(low); });
    high.addEventListener("input", function () { moved(high); });
    least.addEventListener("input", fromBoxes);
    most.addEventListener("input", fromBoxes);
    return function (next) {
      scale = next;
      if (scale) {
        least.placeholder = "from " + scale.low.toLocaleString("en") + unit;
        most.placeholder = "to " + scale.high.toLocaleString("en") + unit;
      } else {
        least.placeholder = "at least";
        most.placeholder = "at most";
      }
      fromBoxes();
    };
  }
  function filterForm() {
    var form = document.querySelector("form.filter");
    if (!form) {
      return;
    }
    var type = form.querySelector("select[name=type]");
    var length = form.querySelector("[data-range=length]");
    var gc = form.querySelector("[data-range=gc]");
    var go = form.querySelector("[data-go]");
    if (gc) {
      slider(gc, "%")(linear(0, 100, 0.5));
    }
    var lengthScale = length ? slider(length, " bp") : null;
    var count = go ? go.querySelector("[data-go-count]") : null;
    var boxes = go ? go.querySelectorAll("input[type=checkbox]") : [];
    function tally() {
      var ticked = Array.prototype.filter.call(boxes, function (box) { return box.checked; });
      if (count) {
        count.textContent = ticked.length ? ticked.length + " picked" : "Pick";
      }
    }
    Array.prototype.forEach.call(boxes, function (box) {
      box.addEventListener("change", tally);
    });
    /* The list of terms drops down over the page; a click elsewhere or Escape
       folds it away. */
    var pick = go ? go.querySelector("details.go-pick") : null;
    if (pick) {
      document.addEventListener("click", function (event) {
        if (pick.open && !pick.contains(event.target)) {
          pick.open = false;
        }
      });
      document.addEventListener("keydown", function (event) {
        if (event.key === "Escape" && pick.open) {
          pick.open = false;
          pick.querySelector("summary").focus();
        }
      });
    }
    function follow() {
      var option = type.options[type.selectedIndex];
      if (lengthScale) {
        var shortest = Number(option.getAttribute("data-shortest"));
        var longest = Number(option.getAttribute("data-longest"));
        lengthScale(shortest > 0 && longest > shortest ? logarithmic(shortest, longest) : null);
      }
      if (go) {
        /* A field that is disabled is not sent, so a hidden GO term asks nothing. */
        var genes = type.value === "gene";
        go.hidden = !genes;
        Array.prototype.forEach.call(go.querySelectorAll("input"), function (input) {
          input.disabled = !genes;
        });
      }
    }
    if (type) {
      type.addEventListener("change", follow);
      follow();
    }
    /* Boxes left empty set no bound: they are left out of the address. */
    form.addEventListener("formdata", function (event) {
      ["min_length", "max_length", "min_gc", "max_gc", "go"].forEach(function (name) {
        var kept = event.formData.getAll(name).filter(function (value) { return value !== ""; });
        event.formData.delete(name);
        kept.forEach(function (value) { event.formData.append(name, value); });
      });
    });
  }
  function ready() {
    start();
    blastForm();
    copyButtons();
    filterForm();
  }
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", ready);
  } else {
    ready();
  }
})();
