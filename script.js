// Gauss-Jordan Calculator
document.getElementById('calculateGJ').addEventListener('click', gaussJordan);
document.getElementById('clearMatrix').addEventListener('click', clearMatrix);
document.getElementById('exampleMatrix').addEventListener('click', loadExampleMatrix);

// Runge-Kutta Calculator
document.getElementById('calculateRK').addEventListener('click', rungeKutta);
document.querySelectorAll('.func-example').forEach(button => {
  button.addEventListener('click', function() {
    document.getElementById('fx').value = this.getAttribute('data-func');
  });
});

// Fungsi Gauss-Jordan
function gaussJordan() {
  let input = document.getElementById('matrix').value.trim();
  if (!input) {
    showError('gjResult', 'Masukkan matriks terlebih dahulu!');
    return;
  }
  
  let rows = input.split('\n');
  let a = rows.map(r => r.trim().split(/\s+/).map(Number));
  let n = a.length;
  
  // Validasi input
  for (let i = 0; i < n; i++) {
    if (a[i].length !== n + 1) {
      showError('gjResult', `Baris ${i+1} harus memiliki ${n+1} elemen (koefisien + konstanta)`);
      return;
    }
    for (let j = 0; j < a[i].length; j++) {
      if (isNaN(a[i][j])) {
        showError('gjResult', `Elemen tidak valid pada baris ${i+1}, kolom ${j+1}`);
        return;
      }
    }
  }
  
  let steps = [`Matriks augmented awal:`];
  steps.push(formatMatrix(a));
  
  // Proses eliminasi Gauss-Jordan
  for (let i = 0; i < n; i++) {
    // Cari pivot maksimum pada kolom
    let maxRow = i;
    let maxVal = Math.abs(a[i][i]);
    for (let k = i + 1; k < n; k++) {
      if (Math.abs(a[k][i]) > maxVal) {
        maxVal = Math.abs(a[k][i]);
        maxRow = k;
      }
    }
    
    // Tukar baris jika perlu
    if (maxRow !== i) {
      [a[i], a[maxRow]] = [a[maxRow], a[i]];
      steps.push(`Menukar baris ${i+1} dengan baris ${maxRow+1}:`);
      steps.push(formatMatrix(a));
    }
    
    // Normalisasi baris pivot
    let pivot = a[i][i];
    if (Math.abs(pivot) < 1e-10) {
      showError('gjResult', 'Matriks singular, tidak memiliki solusi unik');
      return;
    }
    
    for (let j = 0; j < a[i].length; j++) {
      a[i][j] = a[i][j] / pivot;
    }
    
    if (pivot !== 1) {
      steps.push(`Membagi baris ${i+1} dengan ${pivot.toFixed(4)}:`);
      steps.push(formatMatrix(a));
    }
    
    // Eliminasi kolom
    for (let k = 0; k < n; k++) {
      if (k !== i) {
        let factor = a[k][i];
        if (factor !== 0) {
          for (let j = 0; j < a[k].length; j++) {
            a[k][j] -= factor * a[i][j];
          }
          steps.push(`Eliminasi baris ${k+1} menggunakan baris ${i+1} (faktor: ${factor.toFixed(4)}):`);
          steps.push(formatMatrix(a));
        }
      }
    }
  }
  
  // Tampilkan hasil
  let result = a.map((r, i) => `x${i+1} = ${r[n].toFixed(6)}`).join('\n');
  document.getElementById('gjResult').textContent = result;
  document.getElementById('gjResult').className = 'result-output success';
  
  // Tampilkan langkah-langkah
  document.getElementById('gjSteps').innerHTML = `
    <h4><i class="fas fa-list-ol"></i> Langkah-langkah Penyelesaian:</h4>
    <ol>${steps.map(step => `<li>${step}</li>`).join('')}</ol>
  `;
}

// Fungsi Runge-Kutta
function rungeKutta() {
  // Ambil nilai input
  let fx = document.getElementById('fx').value;
  let x0 = parseFloat(document.getElementById('x0').value);
  let y0 = parseFloat(document.getElementById('y0').value);
  let h = parseFloat(document.getElementById('h').value);
  let xn = parseFloat(document.getElementById('xn').value);
  
  // Validasi input
  if (!fx || isNaN(x0) || isNaN(y0) || isNaN(h) || isNaN(xn)) {
    showError('rkResult', 'Semua field harus diisi dengan angka yang valid!');
    return;
  }
  
  if (h <= 0) {
    showError('rkResult', 'Step size (h) harus lebih besar dari 0!');
    return;
  }
  
  if (xn <= x0) {
    showError('rkResult', 'Nilai akhir (xn) harus lebih besar dari nilai awal (x0)!');
    return;
  }
  
  // Definisikan fungsi
  let f;
  try {
    f = new Function('x', 'y', `return ${fx};`);
    // Test fungsi
    f(x0, y0);
  } catch (e) {
    showError('rkResult', `Fungsi tidak valid: ${e.message}`);
    return;
  }
  
  // Inisialisasi
  let x = x0;
  let y = y0;
  let iterations = [];
  let iterationCount = 0;
  
  // Header hasil
  let output = `<div class="result-header">
                  <span>Iterasi</span>
                  <span>x</span>
                  <span>y</span>
                </div>`;
  
  // Iterasi pertama (kondisi awal)
  iterations.push({
    iter: iterationCount,
    x: x.toFixed(4),
    y: y.toFixed(6)
  });
  
  // Proses iterasi
  while (x + 1e-10 < xn) {
    iterationCount++;
    
    // Hitung k1, k2, k3, k4
    let k1 = h * f(x, y);
    let k2 = h * f(x + h/2, y + k1/2);
    let k3 = h * f(x + h/2, y + k2/2);
    let k4 = h * f(x + h, y + k3);
    
    // Update y
    y = y + (k1 + 2*k2 + 2*k3 + k4) / 6;
    x = x + h;
    
    // Simpan hasil iterasi
    iterations.push({
      iter: iterationCount,
      x: x.toFixed(4),
      y: y.toFixed(6),
      k1: k1.toFixed(6),
      k2: k2.toFixed(6),
      k3: k3.toFixed(6),
      k4: k4.toFixed(6)
    });
    
    // Jika x melebihi xn, adjust
    if (x > xn && Math.abs(x - xn) > 1e-10) {
      let lastStep = xn - (x - h);
      x = x - h;
      y = y - (k1 + 2*k2 + 2*k3 + k4) / 6;
      h = lastStep;
    }
  }
  
  // Buat output
  iterations.forEach(iter => {
    output += `<div class="iteration">
                <span>${iter.iter}</span>
                <span>${iter.x}</span>
                <span>${iter.y}</span>
              </div>`;
  });
  
  // Tampilkan hasil
  document.getElementById('rkResult').innerHTML = output;
  
  // Tampilkan hasil akhir
  document.getElementById('finalResult').innerHTML = `
    <p><i class="fas fa-check-circle"></i> Solusi ditemukan!</p>
    <p>Pada x = ${x.toFixed(4)}, y ≈ ${y.toFixed(6)}</p>
    <p>Menggunakan ${iterationCount} iterasi dengan step size = ${h.toFixed(4)}</p>
  `;
  
  // Tampilkan detail iterasi pertama (sebagai contoh)
  if (iterations.length > 1) {
    let firstIter = iterations[1];
    document.getElementById('finalResult').innerHTML += `
      <div class="solution-steps" style="margin-top:10px;">
        <p><strong>Detail iterasi pertama:</strong></p>
        <p>k₁ = h * f(x₀, y₀) = ${firstIter.k1}</p>
        <p>k₂ = h * f(x₀ + h/2, y₀ + k₁/2) = ${firstIter.k2}</p>
        <p>k₃ = h * f(x₀ + h/2, y₀ + k₂/2) = ${firstIter.k3}</p>
        <p>k₄ = h * f(x₀ + h, y₀ + k₃) = ${firstIter.k4}</p>
        <p>y₁ = y₀ + (k₁ + 2k₂ + 2k₃ + k₄)/6 = ${firstIter.y}</p>
      </div>
    `;
  }
}

// Fungsi helper
function formatMatrix(matrix) {
  return matrix.map(row => 
    '| ' + row.map(val => val.toFixed(4).padStart(8)).join(' ') + ' |'
  ).join('\n');
}

function showError(elementId, message) {
  document.getElementById(elementId).textContent = `❌ Error: ${message}`;
  document.getElementById(elementId).className = 'result-output error';
  
  if (elementId === 'gjResult') {
    document.getElementById('gjSteps').innerHTML = '';
  } else {
    document.getElementById('finalResult').innerHTML = '';
  }
}

function clearMatrix() {
  document.getElementById('matrix').value = '';
  document.getElementById('gjResult').textContent = 'Hasil akan ditampilkan di sini...';
  document.getElementById('gjResult').className = 'result-output';
  document.getElementById('gjSteps').innerHTML = '';
}

function loadExampleMatrix() {
  const examples = [
    `2 1 -1 8
-3 -1 2 -11
-2 1 2 -3`,
    `1 2 3 9
2 3 1 10
3 1 2 11`,
    `3 2 -1 5
2 -2 4 -2
-1 0.5 -1 0`
  ];
  
  const randomExample = examples[Math.floor(Math.random() * examples.length)];
  document.getElementById('matrix').value = randomExample;
}

// Inisialisasi style untuk result output
document.addEventListener('DOMContentLoaded', function() {
  const style = document.createElement('style');
  style.textContent = `
    .result-output.success {
      border-left-color: #27ae60;
      background-color: #e8f5e9;
    }
    .result-output.error {
      border-left-color: #e74c3c;
      background-color: #ffebee;
      color: #c0392b;
    }
  `;
  document.head.appendChild(style);
});