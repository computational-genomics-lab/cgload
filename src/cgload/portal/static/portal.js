/* cgload portal: starts the genome browser where a page has one, lets a
   visitor add tracks from files on their own computer, copies a shown
   sequence, and on the BLAST page lets the blastn task be chosen only when the
   program is blastn.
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
  function ready() {
    start();
    blastForm();
    copyButtons();
  }
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", ready);
  } else {
    ready();
  }
})();
