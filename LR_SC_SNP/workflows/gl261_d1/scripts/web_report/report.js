(function () {
    'use strict';
    function connectSelector(id, attribute) {
        var control = document.getElementById(id);
        var panels = document.querySelectorAll('[' + attribute + ']');
        function update() {
            for (var i = 0; i < panels.length; i++) {
                panels[i].hidden = panels[i].getAttribute(attribute) !== control.value;
            }
        }
        control.addEventListener('change', update);
        update();
    }
    connectSelector('variant-choice', 'data-variant');
    connectSelector('vaf-choice', 'data-vaf');

    var data = JSON.parse(document.getElementById('site-data').textContent);
    var query = document.getElementById('site-query');
    var type = document.getElementById('site-type');
    var tbody = document.querySelector('#sites tbody');
    var previous = document.getElementById('prev');
    var next = document.getElementById('next');
    var limit = 12;
    var start = 0;
    function populate() {
        var term = query.value.toLowerCase().trim().replace(/,/g, '');
        var filtered = data.filter(function (row) {
            return (!type.value || row[2] === type.value) &&
                (row[0].toLowerCase().indexOf(term) >= 0 || row[1].toLowerCase().indexOf(term) >= 0);
        });
        var visible = filtered.slice(start, start + limit);
        tbody.textContent = '';
        visible.forEach(function (row) {
            var tr = tbody.insertRow();
            row.forEach(function (cell) {tr.insertCell().textContent = cell;});
        });
        document.getElementById('site-count').textContent = filtered.length ?
            (start + 1) + '–' + (start + visible.length) + ' of ' + filtered.length.toLocaleString() + ' sites' : 'No sites match';
        previous.disabled = start === 0;
        next.disabled = start + limit >= filtered.length;
    }
    function reset() {start = 0; populate();}
    query.addEventListener('input', reset);
    type.addEventListener('change', reset);
    previous.addEventListener('click', function () {if (start >= limit) {start -= limit; populate();}});
    next.addEventListener('click', function () {if (!next.disabled) {start += limit; populate();}});
    populate();
}());
