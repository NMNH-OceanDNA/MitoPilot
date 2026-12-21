// The Assemble / Annotate / Export sample tables, named once. The output id
// is "table" namespaced by module, so the three ids below are what the app
// mounts today; .mp-sample-table is the class the modules are moving to.
window.MP_SAMPLE_TABLES =
  '#assemble-table, #annotate-table, #export-table, .mp-sample-table';

// One help affordance: every [data-toggle="mp-popover"] on the page (modals
// and dynamically rendered UI included) opens its data-content in a
// Bootstrap 3 popover on click. Opened and closed by hand, one at a time: a
// click elsewhere, Escape, scrolling, a modal opening or closing, or the icon
// being re-rendered away closes it, so none is left stranded on screen.
$( document ).ready(function(){
  if (!$.fn.popover) return;
  var open = null, toolOpen = false;
  window.mpHidePopovers = function() {
    if (open) {
      $(open).attr('aria-expanded', 'false').popover('destroy');
      open = null;
    }
    $('body > .popover').remove();
    if (toolOpen) $('.mp-tool-help-popover').hide();
    toolOpen = false;
    $('[data-toggle="mp-tool-help"]').attr('aria-expanded', 'false');
  };
  // tool documentation: same rules, in its own wide scrolling panel
  $(document).on('click', '[data-toggle="mp-tool-help"]', function(e) {
    e.preventDefault();
    e.stopPropagation();
    var panel = $(this).siblings('.mp-tool-help-popover'), again = panel.is(':visible');
    mpHidePopovers();
    if (again) return;
    panel.show();
    toolOpen = true;
    $(this).attr('aria-expanded', 'true');
  });
  $(document).on('click', '[data-toggle="mp-popover"]', function(e) {
    e.preventDefault();
    e.stopPropagation();
    var el = this, again = open === el;
    mpHidePopovers();
    if (again) return;
    $(el).popover({ trigger: 'manual', placement: 'auto right', container: 'body', html: true })
      .popover('show').attr('aria-expanded', 'true');
    open = el;
  });
  $(document).on('click', function(e) {
    if ((open || toolOpen) && !$(e.target).closest('.popover, .mp-tool-help-popover, [data-toggle="mp-popover"]').length) mpHidePopovers();
  });
  $(document).on('keydown', function(e) {
    if (e.key === 'Escape' && (open || toolOpen)) mpHidePopovers();
  });
  $(document).on('keydown', '.mp-help-icon', function(e) {
    if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); this.click(); }
  });
  document.addEventListener('scroll', function(e) {
    var t = e.target;
    if ((open || toolOpen) && !(t.closest && t.closest('.popover, .mp-tool-help-popover'))) mpHidePopovers();
  }, true);
  $(document).on('show.bs.modal hide.bs.modal', function() { mpHidePopovers(); });
  $(document).on('shiny:value', function() {
    setTimeout(function() { if (open && !document.body.contains(open)) mpHidePopovers(); }, 50);
  });
});

// Update open/close state of details elements
$( document ).ready(function(){
  Shiny.addCustomMessageHandler('toggleDetails', function(params) {
    // console.log(params.id);
    $("#" + params.id).attr('open', params.state);
  });
});

// Clipboard helper
$( document ).ready(function(){
  Shiny.addCustomMessageHandler('copy_to_clipboard', function(params) {
    navigator.clipboard.writeText(params.text)
  });
});


$( document ).ready(function(){
  Shiny.addCustomMessageHandler('rightScroll', function(params) {
    // Get the header element
    var header = document.getElementsByClassName('biojs_msa_rheader')[0];
    var maxScrollLeft = header.scrollWidth - header.clientWidth;
    header.scrollLeft = maxScrollLeft;
    var scrollEvent = new Event('scroll');
    header.dispatchEvent(scrollEvent);
  });
});

// msa.js measures its container once, when it renders. A modal still fading
// in can measure as zero width, and a window that shrinks afterwards leaves
// the alignment wider than the dialog. Ask the server to draw again any
// alignment that overflows its box: on modal show, section open, and resize.
$( document ).ready(function(){
  function relayout(root) {
    Array.prototype.forEach.call(root.querySelectorAll('.msaR'), function(el) {
      if (el.parentNode && el.scrollWidth > el.parentNode.clientWidth + 2) {
        Shiny.setInputValue(el.id + '_relayout', Date.now(), {priority: 'event'});
      }
    });
  }
  $(document).on('shown.bs.modal', '#shiny-modal', function() { relayout(this); });
  document.addEventListener('toggle', function(e) {
    var d = e.target;
    if (d.tagName === 'DETAILS' && d.open) setTimeout(function() { relayout(d); }, 0);
  }, true);
  var t;
  window.addEventListener('resize', function() {
    clearTimeout(t); t = setTimeout(function() { relayout(document); }, 200);
  });
});

// Center the MSA viewer on a given alignment column (conflict-block navigation)
// Scrolls the same horizontally-overflowing element the rightScroll handler
// uses (.biojs_msa_rheader); the seqblock is a fixed-size canvas and does not
// itself overflow, so scrolling it has no effect.
// root: the element holding the alignment (document for the only one on the page)
window.mpMsaScrollToCol = function(root, col, alnLen) {
  if (!root) return;
  var attempts = 0;
  function tryScroll() {
    var el = root.getElementsByClassName('biojs_msa_rheader')[0]
          || root.getElementsByClassName('biojs_msa_seqblock')[0];
    if (!el || !el.scrollWidth || el.scrollWidth <= el.clientWidth) {
      if (attempts++ < 20) { setTimeout(tryScroll, 150); }
      return;
    }
    var colWidth = el.scrollWidth / alnLen;
    var target = (col - 0.5) * colWidth - el.clientWidth / 2;
    var maxScroll = el.scrollWidth - el.clientWidth;
    target = Math.max(0, Math.min(target, maxScroll));
    el.scrollLeft = target;
    el.dispatchEvent(new Event('scroll'));
  }
  tryScroll();
};
$( document ).ready(function(){
  Shiny.addCustomMessageHandler("msaScrollToCol", function(params) {
    mpMsaScrollToCol(document, params.col, params.alnLen);
  });
});

// auto scrolling of progress box
$( document ).ready(function(){
  Shiny.addCustomMessageHandler("scrollProgress", function(params) {
    var objDiv = document.getElementById(params.id);
    if(objDiv) {
        objDiv.scrollTop = objDiv.scrollHeight
    }
  });
});

// Sample-table resize: the CSS handle (resize: vertical) writes an inline
// height, which then sticks and stops the table re-fitting the window. On
// window resize, clear that inline height so the stylesheet calc() takes
// over again and the table stays fully displayed.
$( document ).ready(function(){
  window.addEventListener('resize', function() {
    document.querySelectorAll('.mp-table-resize').forEach(function(el) {
      el.style.height = '';
    });
  });
});

// Add an "All" choice to the sample-table page-size dropdowns. reactable
// (0.4.5) has no native "All", so append an option with a very large page size
// (shows every filtered row). A MutationObserver re-adds it after reactable
// re-renders the select.
$( document ).ready(function(){
  var GATED_ALL = window.MP_SAMPLE_TABLES;
  var ALL_PAGE_SIZE = 1000000;

  function addAllOption(select) {
    if (!select || select.querySelector('option[data-mp-all]')) return;
    var opt = document.createElement('option');
    opt.value = String(ALL_PAGE_SIZE);
    opt.text = 'All';
    opt.setAttribute('data-mp-all', '1');
    select.appendChild(opt);
  }

  function refreshAllOptions() {
    document.querySelectorAll(GATED_ALL).forEach(function(tbl) {
      tbl.querySelectorAll('.rt-page-size-select').forEach(addAllOption);
    });
  }

  refreshAllOptions();
  new MutationObserver(refreshAllOptions)
    .observe(document.body, { childList: true, subtree: true });
});

// Shift-click range selection for the main sample reactable tables.
// reactable (0.4.5) has no native range selection, so we drive it on the
// client: a plain click stores an "anchor" row, and a shift-click selects
// every row between the anchor and the clicked row by programmatically
// clicking their selection checkboxes. Additive only (never deselects).
$( document ).ready(function(){
  var GATED = window.MP_SAMPLE_TABLES;
  var anchors = {}; // per-table anchor index, keyed by table element id

  // Rows on the current page that carry a selection checkbox, in visual
  // (DOM) order. Excludes the select-all header (in .rt-thead) and any
  // pagination padding rows (no checkbox).
  function selectableRows(tbody) {
    return Array.prototype.filter.call(
      tbody.querySelectorAll('.rt-tr'),
      function(r) { return r.querySelector('input.rt-select-input'); }
    );
  }

  // Stop shift-click from highlighting cell text inside the gated tables.
  document.addEventListener('mousedown', function(e) {
    if (e.shiftKey && e.target.closest && e.target.closest(GATED)) {
      e.preventDefault();
    }
  }, true);

  document.addEventListener('click', function(e) {
    if (!e.isTrusted) return;                 // ignore our own synthetic clicks
    if (!e.target.closest) return;
    if (e.target.closest('a, button')) return; // leave link/icon actions alone
    var table = e.target.closest(GATED);
    if (!table) return;
    var row = e.target.closest('.rt-tr');
    if (!row || !row.querySelector('input.rt-select-input')) return;
    var tbody = row.closest('.rt-tbody');
    if (!tbody) return;

    var rows = selectableRows(tbody);
    var idx = rows.indexOf(row);
    if (idx < 0) return;
    var id = table.id;
    var anchor = anchors[id];

    if (e.shiftKey && anchor != null && anchor < rows.length) {
      var lo = Math.min(anchor, idx);
      var hi = Math.max(anchor, idx);
      // One state update for the whole range; per-row clicks re-render the
      // table and message the server once per row.
      var inst = window.Reactable && Reactable.getInstance && Reactable.getInstance(id);
      if (inst && inst.setRowsSelected && inst.page && inst.page.length === rows.length) {
        var ids = Object.keys(inst.state.selectedRowIds || {});
        for (var i = lo; i <= hi; i++) {
          if (i !== idx) ids.push(inst.page[i].id);  // reactable toggles the clicked row
        }
        inst.setRowsSelected(ids);
      } else {
        for (var j = lo; j <= hi; j++) {
          if (j === idx) continue;
          var cb = rows[j].querySelector('input.rt-select-input');
          if (cb && !cb.checked) cb.click();
        }
      }
      if (window.getSelection) window.getSelection().removeAllRanges();
      // Keep the anchor so successive shift-clicks re-extend from it.
    } else {
      anchors[id] = idx;                      // plain click sets a new anchor
    }
  }, true);
});

// Name the current module in the browser tab, so a window switcher, a
// bookmark and a second window all say which step the tab is on.
$(document).on('shiny:inputchanged', function(e) {
  if (e.name === 'mode' && e.value) document.title = 'MitoPilot - ' + e.value;
});
$(document).on('shiny:connected', function() {
  document.title = 'MitoPilot - ' + ($('#mode input:checked').val() || 'Assemble');
});

// Export Data token chips: a chip inserts its text at the cursor of the header
// box last focused in the same modal (the FASTA header box by default).
$(document).on('focusin', 'textarea', function() {
  var list = $(this).closest('.modal').find('.mp-token-list');
  if (list.length) list.attr('data-target', this.id);
});
$(document).on('click', '.mp-token-chip', function(e) {
  e.preventDefault();
  var box = document.getElementById($(this).closest('.mp-token-list').attr('data-target'));
  if (!box) return;
  var ins = this.getAttribute('data-insert');
  var n = mpHlLock(box), s = Math.max(n, box.selectionStart), t = Math.max(n, box.selectionEnd), v = box.value;
  box.value = v.slice(0, s) + ins + v.slice(t);
  box.selectionStart = box.selectionEnd = s + ins.length;
  box.focus();
  $(box).trigger('input').trigger('change');
});
// Chips whose column is empty for some records of the chosen export group turn
// warning-orange, with the count in the tooltip.
function mpTokenFlags(modal) {
  var list = modal.find('.mp-token-list');
  if (!list.length) return;
  var group = modal.find('select[id$="export_group"]').val();
  var totals = JSON.parse(list.attr('data-totals') || '{}');
  var n = totals[group] || 0;
  list.find('.mp-token-chip').each(function() {
    var m = JSON.parse(this.getAttribute('data-missing') || '{}')[group] || 0;
    var base = this.getAttribute('data-title') || '';
    $(this).toggleClass('mp-token-missing', m > 0);
    this.title = m > 0 ? base + '\nMissing for ' + m + ' of ' + n + ' records in this group' : base;
  });
  modal.find('textarea.mp-hl').each(function() { mpHlRender(this); });
}
$(document).on('change', 'select[id$="export_group"]', function() {
  mpTokenFlags($(this).closest('.modal'));
});
$(document).on('shown.bs.modal', function(e) { mpTokenFlags($(e.target)); });
$(document).on('input', '.mp-token-filter', function() {
  var q = this.value.toLowerCase();
  var list = $(this).closest('.mp-token-list');
  list.find('.mp-token-chip').each(function() {
    $(this).toggle($(this).text().toLowerCase().indexOf(q) !== -1);
  });
  if (q) list.find('details').attr('open', '');
});

// Header boxes: a backdrop behind each transparent textarea draws a coloured
// pill under every {field}, keyed by the Available metadata group it is in.
function mpTokMap(modal) {
  var m = {};
  modal.find('.mp-token-group').each(function() {
    var src = (this.className.match(/mp-src-(\w+)/) || [])[1] || 'other';
    $(this).find('.mp-token-chip').each(function() {
      var miss = this.classList.contains('mp-token-missing');
      (this.getAttribute('data-insert').match(/\{[^{}]*\}/g) || []).forEach(function(t) {
        if (!(t in m)) m[t] = {src: src, miss: miss};
      });
    });
  });
  return m;
}
function mpTokSrc(map, t) {
  var src = /^\{nmnh_/.test(t) ? 'nmnh' : t === '{completeness}' ? 'completeness' : (map[t] ? map[t].src : 'other');
  return 'mp-src-' + src + (map[t] && map[t].miss ? ' mp-hl-miss' : '');
}
function mpHlRender(box) {
  var back = box.previousElementSibling;
  if (!back || !back.classList.contains('mp-hl-back')) return;
  var cs = getComputedStyle(box);
  ['fontFamily', 'fontSize', 'lineHeight', 'letterSpacing', 'paddingTop', 'paddingBottom',
   'paddingLeft', 'borderTopWidth', 'borderBottomWidth', 'borderLeftWidth', 'borderRightWidth'
  ].forEach(function(k) { back.style[k] = cs[k]; });
  var sb = Math.max(0, box.offsetWidth - box.clientWidth - parseFloat(cs.borderLeftWidth) - parseFloat(cs.borderRightWidth));
  back.style.paddingRight = (parseFloat(cs.paddingRight) + sb) + 'px';
  var map = mpTokMap($(box).closest('.modal'));
  var n = mpHlLock(box);
  var esc = box.value.slice(n).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  back.innerHTML = (n ? '<span class="mp-hl-lock">' + box.value.slice(0, n) + '</span>' : '') + esc
    .replace(/\[[^\[\]{}=]*=/g, '<span class="mp-hl-mod">$&</span>')
    .replace(/\{[^{}]*\}/g, function(t) { return '<mark class="' + mpTokSrc(map, t) + '">' + t + '</mark>'; }) + '\n';
  back.scrollTop = box.scrollTop;
}
function mpHlInit(modal) {
  modal.find('textarea.mp-hl').each(function() {
    if (!this.previousElementSibling || !this.previousElementSibling.classList.contains('mp-hl-back')) {
      $(this).wrap('<div class="mp-hl-wrap"></div>').before('<div class="mp-hl-back" aria-hidden="true"></div>');
    }
    mpHlRender(this);
  });
  var open = true;
  try { open = localStorage.getItem('mpHdrPreview') !== '0'; } catch (e) {}
  modal.find('details.mp-hdr-preview').prop('open', open);
  // narrow windows: the metadata drawer starts folded
  if (window.matchMedia('(max-width: 819px)').matches) {
    modal.find('.mp-export-side details.mp-meta-panel').prop('open', false);
  }
}
$(document).on('shown.bs.modal', function(e) { mpHlInit($(e.target)); });
// The record name that opens a header is locked: edits that reach into it are refused.
function mpHlLock(box) {
  var k = box.getAttribute('data-lock');
  return k && box.value.indexOf(k + ' ') === 0 ? k.length + 1 : 0;
}
$(document).on('beforeinput', 'textarea.mp-hl', function(e) {
  var n = mpHlLock(this), s = this.selectionStart;
  var back = s === this.selectionEnd && /Backward/.test(e.originalEvent.inputType || '');
  if (n && (s < n || (back && s === n))) e.preventDefault();
});
// A FASTA header is one line: no Enter, and pasted line breaks become spaces.
$(document).on('keydown', 'textarea.mp-hl', function(e) { if (e.key === 'Enter') e.preventDefault(); });
$(document).on('input', 'textarea.mp-hl', function() {
  if (!/[\r\n\t]/.test(this.value)) return;
  var s = this.selectionStart;
  this.value = this.value.replace(/[\r\n\t]+/g, ' ');
  this.selectionStart = this.selectionEnd = s;
});
$(document).on('input change focus mouseup', 'textarea.mp-hl', function() { mpHlRender(this); });
document.addEventListener('scroll', function(e) {
  if (e.target.classList && e.target.classList.contains('mp-hl')) mpHlRender(e.target);
}, true);
document.addEventListener('toggle', function(e) {
  if (!e.target.classList || !e.target.classList.contains('mp-hdr-preview')) return;
  try { localStorage.setItem('mpHdrPreview', e.target.open ? '1' : '0'); } catch (err) {}
}, true);
$(document).on('shiny:value', function(e) {
  if (!/_preview$/.test(e.name)) return;
  setTimeout(function() {
    var el = $(document.getElementById(e.name));
    var map = mpTokMap(el.closest('.modal'));
    el.find('.mp-hl-tok[data-tok]').each(function() {
      this.className += ' ' + mpTokSrc(map, this.getAttribute('data-tok'));
    });
  }, 0);
});

// A "?" inside a <summary> opens its popover without folding the section
$(document).on('click', 'summary .mp-help-icon, label .mp-help-icon', function(e) { e.preventDefault(); });

// Imported gene-name review: chips and selects follow the table's filters.
window.mpGN = {
  esc: function(s) {
    return String(s === null || s === undefined ? '' : s).replace(/&/g, '&amp;')
      .replace(/"/g, '&quot;').replace(/</g, '&lt;');
  },
  select: function(ci, input, opts) {
    var e = mpGN.esc, cur = ci.value === null || ci.value === undefined ? '(drop)' : String(ci.value);
    if (!opts.some(function(o) { return o[0] === cur; })) opts = opts.concat([[cur, cur]]);
    return '<select class="form-control input-sm mp-gn-pick" aria-label="Gene for ' + e(ci.row.label) +
      '" data-input="' + input + '" data-raw="' + e(ci.row.raw_name) + '" data-ft="' + e(ci.row.feature_type) +
      '" onclick="event.stopPropagation()" onchange="mpGN.pick(this)">' +
      opts.map(function(o) {
        return '<option value="' + e(o[0]) + '"' + (o[0] === cur ? ' selected' : '') + '>' + e(o[1]) + '</option>';
      }).join('') + '</select>';
  },
  pick: function(el) {
    if (!el.value) return;
    Shiny.setInputValue(el.dataset.input, { raw_name: el.dataset.raw, feature_type: el.dataset.ft, gene: el.value },
                        { priority: 'event' });
  },
  chip: function(tbl, v) { Reactable.setFilter(tbl, 'status', v || undefined); },
  mark: function(tbl) {
    mpGN.unsz(false);
    var f = {};
    try { Reactable.getState(tbl).filters.forEach(function(x) { f[x.id] = x.value; }); } catch (e) { return; }
    document.querySelectorAll('.mp-gn-chip[data-tbl="' + tbl + '"]').forEach(function(el) {
      var on = el.dataset.v === (f.status || '');
      el.classList.toggle('active', on);
      el.setAttribute('aria-pressed', on ? 'true' : 'false');
    });
    document.querySelectorAll('select.mp-gn-filter[data-tbl="' + tbl + '"]').forEach(function(el) {
      el.value = f[el.dataset.col] || '';
    });
  },
  open: function(tbl) {
    $('#shiny-modal').one('hidden.bs.modal', function() { mpGN.unsz(true); });
  },
  // selectize fires the native change, so the inline onchange still sends the pick
  szs: [],
  sz: function(el) {
    if (el.selectize) return;
    var s = $(el).selectize({
      create: false, maxOptions: 200, dropdownParent: 'body', openOnFocus: true, closeAfterSelect: true,
      score: function(q) {
        var re = new RegExp('(^|[ (])' + q.replace(/[.*+?^${}()|[\]\\]/g, '\\$&'), 'i');
        return function(it) { return re.test(it.text) ? 1 : 0; };
      },
      onChange: function(v) { if (v) this.lastGood = v; },
      onBlur: function() { if (!this.getValue()) this.setValue(this.lastGood, true); }
    })[0].selectize;
    s.lastGood = el.value;
    s.$wrapper.on('click', function(e) { e.stopPropagation(); });
    mpGN.szs.push(s);
    setTimeout(function() { s.focus(); }, 0);
  },
  unsz: function(all) {
    mpGN.szs = mpGN.szs.filter(function(s) {
      if (!all && document.contains(s.$input[0])) return true;
      s.destroy();
      return false;
    });
  },
  cache: {},
  detail: function(ri, tbl, input) {
    var id = tbl + '-d-' + ri.index;
    if (mpGN.cache[id]) return '<div class="mp-gn-detail" id="' + id + '">' + mpGN.cache[id] + '</div>';
    var r = ri.values || ri.row;
    setTimeout(function() {
      Shiny.setInputValue(input, { raw_name: r.raw_name, feature_type: r.feature_type, id: id }, { priority: 'event' });
    }, 0);
    return '<div class="mp-gn-detail" id="' + id + '"><span class="text-muted">Loading...</span></div>';
  },
  init: function(tbl, v) {
    Object.keys(mpGN.cache).forEach(function(k) { if (k.indexOf(tbl + '-d-') === 0) delete mpGN.cache[k]; });
    mpMV.whenReady(tbl, function() {
      if (v) Reactable.setFilter(tbl, 'status', v);
      if (mpGN[tbl]) mpGN[tbl]();
      mpGN[tbl] = Reactable.onStateChange(tbl, function() { mpGN.mark(tbl); });
      mpGN.mark(tbl);
    });
  }
};
$(document).on('mousedown focusin', '.mp-gn-tbl select[data-raw]', function(e) {
  if (this.selectize) return;
  if (e.type === 'mousedown') {
    e.preventDefault();
    $(this).closest('.rt-td').one('click', function(ev) { ev.stopPropagation(); });
  }
  mpGN.sz(this);
});
$(document).ready(function() {
  Shiny.addCustomMessageHandler('mp-gn-data', function(m) { mpGN.unsz(true); Reactable.setData(m.tbl, m.data); });
  Shiny.addCustomMessageHandler('mp-gn-detail', function(m) {
    mpGN.cache[m.id] = m.html;
    var el = document.getElementById(m.id);
    if (el) el.innerHTML = m.html;
  });
});

// Safari has known issues; warn on every page load, then let the user carry on
$(document).ready(function() {
  var ua = navigator.userAgent;
  if (!/Safari/.test(ua) || /Chrome|Chromium|CriOS|FxiOS|Edg|OPR|Android/.test(ua)) return;
  $('<div class="modal fade" tabindex="-1" role="dialog"><div class="modal-dialog"><div class="modal-content">' +
    '<div class="modal-header"><h4 class="modal-title">Safari is not fully supported</h4></div>' +
    '<div class="modal-body">MitoPilot has known display and interaction issues in Safari. ' +
    'For the best experience, open the app in Chrome or Firefox.</div>' +
    '<div class="modal-footer"><button type="button" class="btn btn-default" data-dismiss="modal">Continue anyway</button></div>' +
    '</div></div></div>').appendTo('body').modal().on('hidden.bs.modal', function() { $(this).remove(); });
});

// The step toolbars repeat button ids (run_modal, state, lock). Shiny counts
// clicks per element and drops a value equal to the last one sent, so keep
// same-id counters in step before Shiny's own click handler increments.
document.addEventListener('click', function(e) {
  var el = $(e.target).closest('.action-button[id]')[0];
  if (!el) return;
  var twins = $('[id="' + el.id + '"].action-button');
  if (twins.length < 2) return;
  var m = Math.max.apply(null, twins.map(function() { return $(this).data('val') || 0; }).get());
  twins.data('val', m);
}, true);

// A "hold tight" overlay would otherwise spin forever once the app is gone
$(document).on('shiny:disconnected', function() {
  $('.waiter-overlay-content').html(
    '<h4 style="color:white;">Connection to MitoPilot was lost.</h4>' +
    '<p style="color:white;">Work in progress was not saved. Refresh the page to continue.</p>');
});

// Panels marked data-mp-panel start closed and keep their state across re-renders until the modal closes
(function() {
  var state = {};
  document.addEventListener('toggle', function(e) {
    var k = e.target.dataset && e.target.dataset.mpPanel;
    if (!k) return;
    state[k] = e.target.open;
    window.dispatchEvent(new Event('resize'));
  }, true);
  $(document).on('shiny:value', function() {
    setTimeout(function() {
      $('details[data-mp-panel]').each(function() {
        if (state[this.dataset.mpPanel]) this.open = true;
      });
    }, 0);
  });
  $(document).on('hidden.bs.modal', function() { state = {}; });
})();

// The compare picker closes on a click outside it
document.addEventListener('click', function(e) {
  $('details.mp-cross-pick[open]').each(function() { if (!this.contains(e.target)) this.open = false; });
});
