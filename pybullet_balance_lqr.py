import pybullet as p, numpy as np, time, traceback

r, l = 0.04, 0.10
A = np.loadtxt('A.csv', delimiter=',')
B = np.loadtxt('B.csv', delimiter=',').reshape(4, 1)
Kfull = np.loadtxt('Kl2.csv', delimiter=',')          # LQR için 'Kl.csv'
K, Ki = Kfull[:4], Kfull[4]
L = np.loadtxt('L.csv', delimiter=',')
C = np.array([[1, 0, 0, 0], [0, 0, 1, 0]], dtype=float)

print("K =", K, " Ki =", Ki)
print("gözlemci kutupları:", np.linalg.eigvals(A - L @ C))

dt, umax = 1/240, 0.5
xref_final, t_step, T_end = 0.2, 1.0, 6
.0

try:
    p.connect(p.GUI)
    p.setGravity(0, 0, -9.81)
    p.setTimeStep(dt)
    ground = p.createMultiBody(0, p.createCollisionShape(p.GEOM_PLANE))
    robot = p.loadURDF("robot.urdf", [0, 0, 0.1401], p.getQuaternionFromEuler([0, 0.05, 0]))

    # Sönümü sıfırla, sürtünmeyi yüksek tut (kayma yok varsayımı)
    p.changeDynamics(ground, -1, lateralFriction=1.0)
    for j in (-1, 0, 1):
        p.changeDynamics(robot, j, linearDamping=0, angularDamping=0, jointDamping=0)
    for j in (0, 1):
        p.changeDynamics(robot, j, lateralFriction=1.0, rollingFriction=0, spinningFriction=0)
        p.setJointMotorControl2(robot, j, p.VELOCITY_CONTROL, force=0)   # varsayılan freni kapat

    def measure():
        _, orn = p.getBasePositionAndOrientation(robot)
        theta = p.getEulerFromQuaternion(orn)[1]
        q = 0.5 * (p.getJointState(robot, 0)[0] + p.getJointState(robot, 1)[0])  # bağıl eklem açısı
        x = r * (q + theta)                      # mutlak tekerlek açısı = bağıl + theta
        return np.array([x, theta])

    y0 = measure(); x_off = y0[0]               # x = 0 başlangıç referansı
    xh = np.zeros(4); xi = 0.0
    log = []

    for k in range(int(T_end / dt)):
        t = k * dt
        y = measure(); y[0] -= x_off
        xref = xref_final if t >= t_step else 0.0

        u = float(np.clip(-K @ xh - Ki * xi, -umax, umax))
        p.setJointMotorControlArray(robot, [0, 1], p.TORQUE_CONTROL, forces=[u, u])

        # observer (ileri Euler) ve integral güncellemesi
        xh = xh + dt * (A @ xh + B[:, 0] * u + L @ (y - C @ xh))
        xi = xi + dt * (xref - y[0])

        p.stepSimulation()
        wheel_x = p.getLinkState(robot, 0)[0][0]   # gerçek tekerlek merkezi x (sadece log için)
        log.append([t, y[0], wheel_x, y[1], u, xh[0], xh[2]])
        time.sleep(dt)

    np.savetxt('pybullet_log_lqr.csv', np.array(log), delimiter=',',
               header='t,x_meas,wheel_x,theta,u,xh_x,xh_theta')
    print("bitti, log kaydedildi")
except Exception:
    traceback.print_exc()
finally:
    input("Kapatmak için Enter'a basın...")
    p.disconnect()